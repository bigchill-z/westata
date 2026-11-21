"""The ``intreg`` censoring block's column geometry.

Stata's header is a two-column block exactly 78 wide. For ``intreg``/``tobit`` the left
column is 52 wide (the banner and ``Log likelihood``), which leaves 26 columns for the
right-hand pairs. Those 26 columns come in two shapes, and BOTH put ``=`` in column 70:

    right-aligned label : f"{label:>17} = {value:>6}"    17 + 1 + 1 + 1 + 6 = 26
    left-aligned  label : f"{label:<18}= {value:>6}"     18 +    1 +    6 = 26

What differs is where the label STARTS, and that is the whole reason the split exists:
a 14-character label right-aligned in 17 starts at ``52 + 17 - 14 = 55`` and leaves
exactly ONE space before ``=``, while the left-aligned shape starts it at 52 and leaves
``18 - 14 = 4`` spaces. Stata right-aligns every censoring count, so all four rows of the
block line their labels up against the ``=`` -- they do not flush left.

**The trap this file guards.** The censoring test was ``label.endswith("censored")``,
which matches ``Uncensored``, ``Left-censored`` and ``Right-censored`` but NOT
``Interval-cens.`` -- that label ends in ``"cens."``. So the one row whose label is
*longest* (14 characters, the only one long enough for the difference to show) took the
left-aligned branch and printed four spaces before ``=`` instead of one. Every other row
agrees under either shape, which is why the defect was invisible except on this line:
``Uncensored`` (10) and ``Right-censored`` (14) both happen to sit in the 17-wide field
with room to spare, and the left-aligned rows (``Number of obs``, ``LR chi2(2)``,
``Prob > chi2``) are all short enough that their padding is intentional.

The expected strings below are copied character for character from the captured Stata
run in ``tests/conformance/stata_fixtures/p6p7_outputs.txt:47-50``, whose four censoring
lines have label start columns 59 / 56 / 55 / 55 and ``=`` at column 70 throughout.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws

# The longest label in the block, and the only row where the two shapes disagree.
INTERVAL_CENS_LINE = (
    "                                                       Interval-cens. =     74"
)


@pytest.fixture(scope="module")
def intreg_summary() -> str:
    """``intreg`` on ``auto``, the fit the misalignment was measured on."""

    data = pd.read_csv("docs/data/auto.csv")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fitted = ws.IntervalRegress(
            lower=(data["price"] * 0.9).to_numpy(float),
            upper=(data["price"] * 1.1).to_numpy(float),
            exog=np.column_stack(
                [
                    data["mpg"].to_numpy(float),
                    data["weight"].to_numpy(float),
                    np.ones(len(data)),
                ]
            ),
            param_names=["mpg", "weight", "_cons"],
        ).fit()
    return str(fitted.summary())


def _line_containing(summary: str, needle: str) -> str:
    matches = [line for line in summary.split("\n") if needle in line]
    assert len(matches) == 1, f"expected exactly one line with {needle!r}, got {matches}"
    return matches[0]


# --------------------------------------------------- the exact string Stata prints
def test_the_interval_censoring_row_matches_stata_exactly(intreg_summary: str) -> None:
    """Byte-for-byte equality, not a substring or a column check.

    A column-only assertion would pass for the buggy row too: the buggy line also puts
    ``=`` at column 70, because both shapes are 26 wide. What was wrong is the three
    columns the label gained when it took the left-aligned branch -- so the test has to
    compare the whole string, which is the only form that pins the label's start column.
    """

    assert _line_containing(intreg_summary, "Interval-cens.") == INTERVAL_CENS_LINE


def test_the_label_starts_at_column_55_with_one_space_before_the_equals(
    intreg_summary: str,
) -> None:
    """The geometry the exact string encodes, stated so a failure explains itself."""

    line = _line_containing(intreg_summary, "Interval-cens.")

    assert line.index("Interval-cens.") == 55
    assert line.index("=") == 70
    # The 17-wide label field runs from column 52 to 68; right-aligned in it, the 14-char
    # label occupies 55..68 and column 69 is the single space before "=".
    assert line[55:69] == "Interval-cens."
    assert line[69] == " ", "exactly one space between the label and '='"
    assert line[52:55] == "   ", "the field pads the label on the LEFT"


# ---------------------------------------------------- the rest of the block is right
def test_the_shorter_censoring_label_that_was_already_correct_keeps_its_place(
    intreg_summary: str,
) -> None:
    """``Right-censored`` is 14 characters too, and matched the old suffix test.

    Pinning it stops a "fix" that reflows the whole block: the change must move ONLY the
    ``Interval-cens.`` row, so this line has to stay exactly where it was.
    """

    assert _line_containing(intreg_summary, "Right-censored") == (
        "                                                       Right-censored =      0"
    )


def test_uncensored_and_left_censored_lines_are_unchanged(intreg_summary: str) -> None:
    assert _line_containing(intreg_summary, "Uncensored") == (
        "                                                           Uncensored =      0"
    )
    assert _line_containing(intreg_summary, "Left-censored") == (
        "                                                        Left-censored =      0"
    )


def test_every_censoring_label_is_right_aligned_against_the_equals(
    intreg_summary: str,
) -> None:
    """The general rule, checked across the block rather than one label at a time.

    In Stata all four censoring rows share a ``=`` column and each label ends one space
    before it. Any future long label added to this block has to satisfy the same rule.
    """

    labels = ("Uncensored", "Left-censored", "Right-censored", "Interval-cens.")
    for label in labels:
        line = _line_containing(intreg_summary, label)
        assert line.index("=") == 70, f"{label}: '=' is not in column 70"
        assert line[:69].rstrip().endswith(label), f"{label}: not right-aligned"
        assert len(line[:69].rstrip()) - line.index(label) == len(label), (
            f"{label}: label is not contiguous"
        )


# --------------------------------------------------------------- the 78-column rule
def test_no_printed_line_exceeds_78_characters(intreg_summary: str) -> None:
    too_wide = [(len(line), line) for line in intreg_summary.split("\n") if len(line) > 78]

    assert too_wide == []


def test_every_non_blank_line_is_exactly_78_characters(intreg_summary: str) -> None:
    """Measured on this fit: intreg's every non-blank line IS 78 wide.

    Blank lines are genuinely empty (``""``, not 78 spaces) -- they are the separators --
    so they are the only lines exempt from the width. Asserting equality here is stronger
    than ``<= 78`` and catches a row that gets padded short as well as one that overflows.
    """

    wrong = [
        (len(line), line)
        for line in intreg_summary.split("\n")
        if line != "" and len(line) != 78
    ]

    assert wrong == []


def test_the_summary_has_no_trailing_whitespace_on_rendered_lines(
    intreg_summary: str,
) -> None:
    """Trailing padding would make the width assertions pass while looking wrong."""

    padded = [line for line in intreg_summary.split("\n") if line != line.rstrip()]

    assert padded == []
