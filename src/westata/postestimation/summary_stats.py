"""Stata's ``summarize``: the six-column descriptive table.

``estat_summarize`` already existed, but it renders the ESTIMATION-SAMPLE variant (no ``Obs``
column, headed "Estimation sample regress"). The plain ``summarize`` command -- one of Stata's
most-used -- had no entry point at all, so ``summarize resid`` after ``predict`` could not be
expressed (report cases C05-08 and C09-04 both say "you have to run summarize yourself").

Reference from a live ``summarize k l`` on cobb_douglas.dta::

        Variable |        Obs        Mean    Std. dev.       Min        Max
    -------------+---------------------------------------------------------
               k |         24    234.1667    106.2666        100        431
               l |         24    145.7917    29.61636        100        200

Every row is 71 characters with the pipe at column 13, and the columns end at 25 (Obs),
39 (Mean), 51 (Std. dev.), 62 (Min) and 71 (Max). Values use Stata's ``%9.0g`` (seven
significant digits, no leading zero), so ``106.2666`` and ``29.61636`` sit side by side with
different decimal counts -- a fixed precision would get one of them wrong.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.results.serialisation import ResultSerialisation
from westata.results.summary import stata_number

__all__ = ["SummarizeTable", "summarize"]

#: Column ends, measured by re.finditer on Stata's own DATA row: Obs 25, Mean 37,
#: Std. dev. 49, Min 60, Max 71. The header's words end on the same columns.
_COLUMN_ENDS = (25, 37, 49, 60, 71)


def _stata_number(value: float, *args: Any, **kwargs: Any) -> str:
    """Delegate to the one implementation (R6.1); see results.summary.stata_number."""

    # `summarize`'s column is EIGHT wide, uses the exponent unchanged (no fixed
    # fallback), and pads it to two digits (`2.4e-06` -> `2.40e-06`).  Those three
    # settings are what distinguished this copy from `summary.py`'s; the rule itself
    # is shared, so the difference is a parameter rather than a second implementation.
    return stata_number(value, width=9, fixed_fallback=False, pad_exponent=True)




@dataclass(frozen=True)
class SummarizeTable(ResultSerialisation):
    """The six-column Stata ``summarize`` table.

    Returned by :func:`summarize` unless ``detail=True``. ``str()`` renders
    Stata's table with columns ``Variable | Obs Mean Std. dev. Min Max``;
    values use Stata's ``%9.0g``-style display (seven significant digits, no
    leading zero), so rows have different decimal counts.

    Attributes
    ----------
    rows : list of tuple
        One ``(name, Obs, Mean, Std. dev., Min, Max)`` tuple per variable, in
        report order. Missing statistics are ``nan`` and print as ``.``.

    See Also
    --------
    summarize : Compute this table.
    SummarizeDetail : The ``summarize, detail`` block.

    Notes
    -----
    Mirrors Stata's ``summarize`` (``[R] summarize``). Table geometry was
    measured from captured output: 71-character lines, pipe at column 13, and
    column ends at 25 (Obs), 37 (Mean), 49 (Std. dev.), 60 (Min), 71 (Max).
    The renderer opens with a blank line, as Stata's table does.

    Examples
    --------
    Pseudocode (not executed)::

        table = summarize(data, ["k", "l"])  # Stata: summarize k l
        print(table)
    """

    rows: list[tuple[str, float, float, float, float, float]]

    def __str__(self) -> str:
        # The header's words and the data's values end on DIFFERENT columns for "Std. dev."
        # -- 50 in the header against 49 in the data -- while the other four coincide at
        # 25 / 37 / 60 / 71. Measured with re.finditer on each of Stata's own lines. Using
        # one tuple for both put "Std. dev." one column left of Stata's.
        _header_ends = (25, 37, 50, 60, 71)
        header_pieces: list[str] = [f"{'Variable':>12} |"]
        for word, end in zip(("Obs", "Mean", "Std. dev.", "Min", "Max"), _header_ends):
            used = sum(len(piece) for piece in header_pieces)
            header_pieces.append(" " * max(end - used - len(word), 0) + word)
        # STATA'S TABLE OPENS WITH A BLANK LINE. Measured on `summarize e1` after
        # `quietly regress lnw s expr` + `predict e1, residual`: the output begins with "\n"
        # before the "Variable | Obs ..." header. Without it the block lost a quarter of its
        # line-match rate against Stata (2 of 4), which is why the v3 report scored C04-04,
        # C05-08 and C09-04 -- every `predict ... ; summarize` case -- at 0.00.
        lines = [
            "",
            "".join(header_pieces),
            "-" * 13 + "+" + "-" * 57,
        ]
        for name, count, mean, deviation, minimum, maximum in self.rows:
            # Each field ends on Stata's column; the numbers themselves use %9.0g, so the
            # decimal counts differ from row to row and column to column.
            pieces = [f"{str(name):>12} |"]
            for text, end in zip(
                (
                    f"{count:,.0f}",
                    _stata_number(mean),
                    _stata_number(deviation),
                    _stata_number(minimum),
                    _stata_number(maximum),
                ),
                _COLUMN_ENDS,
            ):
                used = sum(len(piece) for piece in pieces)
                pieces.append(" " * max(end - used - len(text), 0) + text)
            lines.append("".join(pieces))
        return chr(10).join(lines)


#: The nine percentile points Stata prints, in order.
_DETAIL_PERCENTILES = (1, 5, 10, 25, 50, 75, 90, 95, 99)

#: Where each field ENDS, measured from Stata's own `summarize v, detail` on ten values. Every field is
#: right-aligned to its column, so the renderer places text by its right edge:
#:
#:     ' 1%            1              1'                              ends at 15 and 30
#:     '10%          1.5              7       Obs                  10'   ends at 59
#:     '                        Largest       Std. dev.       37.3989'
_DETAIL_ENDS = {"percentile": 15, "extreme": 30, "statistic": 60}
_DETAIL_WIDTH = 61

#: Row layout. The left column skips a row after 25% and after 50%, and the right column's statistics
#: sit on their own schedule; both were read off the capture rather than derived.
_DETAIL_PERCENTILE_ROWS = (0, 1, 2, 3, 5, 7, 8, 9, 10)
_DETAIL_SMALLEST_ROWS = (0, 1, 2, 3)
_DETAIL_LARGEST_ROWS = (7, 8, 9, 10)
_DETAIL_STAT_ROWS = (2, 3, 5, 6, 8, 9, 10)
_DETAIL_HEADING_ROW = 6


@dataclass(frozen=True)
class SummarizeDetail:
    """The Stata ``summarize v, detail`` block: percentiles and extremes beside statistics.

    Returned by :func:`summarize` when ``detail=True`` for one variable.
    ``str()`` renders Stata's detail block with nine percentiles, the smallest
    and largest values, and summary statistics (Obs, Sum of wgt., Mean,
    Std. dev., Variance, Skewness, Kurtosis).

    Attributes
    ----------
    name : str
        Variable name printed as the block heading.
    values : ndarray
        The variable's raw values; non-finite entries are excluded.

    See Also
    --------
    summarize : Compute this block with ``detail=True``.
    SummarizeTable : The ordinary six-column table.

    Notes
    -----
    Mirrors Stata's ``summarize, detail`` (``[R] summarize``). Measured details:
    the default percentile method is ``averaged_inverted_cdf`` (not linear),
    kurtosis is the ORIGINAL (not excess) moment-based value (uniform 1..100
    gives 1.79976), thousands separators are printed (``1,000``), percentiles
    and extremes end at columns 15/30, statistics at 60, and an absent extreme
    slot prints ``.`` rather than a blank.

    Examples
    --------
    Pseudocode (not executed)::

        detail = summarize(data, ["w"], detail=True)  # Stata: summarize w, detail
        print(detail)
    """

    name: str
    values: "np.ndarray"

    def __str__(self) -> str:
        values = np.asarray(self.values, dtype=float)
        values = values[np.isfinite(values)]
        ordered = np.sort(values)
        count = int(ordered.size)

        def number(value: float) -> str:
            return _stata_number(float(value))

        # STATA'S DEFAULT PERCENTILE IS `averaged_inverted_cdf`, NOT `linear`. Measured on a
        # deliberately uneven sample where linear disagreed at seven of nine points; options.md T24
        # records that comparison.
        percentiles = [
            float(np.percentile(ordered, point, method="averaged_inverted_cdf"))
            for point in _DETAIL_PERCENTILES
        ]

        mean = float(np.mean(ordered)) if count else float("nan")
        deviation = float(np.std(ordered, ddof=1)) if count > 1 else float("nan")
        variance = deviation**2 if count > 1 else float("nan")
        centred = ordered - mean if count else ordered
        m2 = float(np.mean(centred**2)) if count else float("nan")
        m3 = float(np.mean(centred**3)) if count else float("nan")
        m4 = float(np.mean(centred**4)) if count else float("nan")
        skewness = m3 / m2**1.5 if m2 > 0 else float("nan")
        # ORIGINAL kurtosis, not the excess one: on the uniform 1..100 series Stata prints 1.79976 and
        # scipy's excess value is -1.20024.
        kurtosis = m4 / m2**2 if m2 > 0 else float("nan")

        statistics = [
            # THOUSANDS SEPARATORS: Stata prints 1,000 for an observation count of one thousand.
            # Measured on a 1000-row sample; the earlier "%.0f" gave 1000 and the column shifted.
            ("Obs", f"{count:,.0f}"),
            ("Sum of wgt.", f"{count:,.0f}"),
            ("Mean", number(mean)),
            ("Std. dev.", number(deviation)),
            ("Variance", number(variance)),
            ("Skewness", number(skewness)),
            ("Kurtosis", number(kurtosis)),
        ]

        # A CHARACTER GRID, not accumulating string widths: the columns overlap (a value can reach back
        # past its neighbour's label) so every field is written into its absolute position.
        grid = [[" "] * _DETAIL_WIDTH for _ in range(11)]

        def put(row: int, start: int, text: str) -> None:
            if not text:
                return
            start = max(start, 0)
            if start + len(text) > _DETAIL_WIDTH:
                start = _DETAIL_WIDTH - len(text)
            grid[row][start : start + len(text)] = text

        def put_end(row: int, column: str, text: str) -> None:
            put(row, _DETAIL_ENDS[column] - len(text) + 1, text)

        for slot, row in enumerate(_DETAIL_PERCENTILE_ROWS):
            label = f"{_DETAIL_PERCENTILES[slot]}%"
            put(row, 2 - len(label) + 1, label)
            put_end(row, "percentile", number(percentiles[slot]))

        for slot, row in enumerate(_DETAIL_SMALLEST_ROWS):
            # AN ABSENT SLOT PRINTS A DOT, not a blank. Measured on a two-value sample, where Stata
            # shows "." for the three smallest slots it cannot fill:
            #
            #     '10%            1              .       Obs                   2'
            put_end(
                row,
                "extreme",
                number(ordered[slot]) if slot < count else ".",
            )

        for slot, row in enumerate(_DETAIL_LARGEST_ROWS):
            # The largest values ascend with the row: 41, 67, 89, 103 for ten values. A slot the
            # sample cannot fill prints ".", the same rule as the smallest column.
            index = count - 4 + slot
            put_end(
                row,
                "extreme",
                number(ordered[index]) if 0 <= index < count else ".",
            )

        for (label, rendered), row in zip(statistics, _DETAIL_STAT_ROWS):
            put(row, 38, label)
            put_end(row, "statistic", rendered)

        put(_DETAIL_HEADING_ROW, 24, "Largest")
        put(_DETAIL_HEADING_ROW, 38, "Std. dev.")

        body = ["".join(cells).rstrip() for cells in grid]
        mean_row = _DETAIL_STAT_ROWS[2]
        # Stata leaves a blank line between the Sum-of-wgt row and the Mean row.
        if mean_row > 0:
            body[mean_row - 1] = ""

        return chr(10).join(
            ["", " " * 30 + self.name, "-" * _DETAIL_WIDTH, "      Percentiles      Smallest"]
            + body
        )


def summarize(
    data: Any,
    variables: Sequence[str] | None = None,
    *,
    weights: Any = None,
    detail: bool = False,
) -> Any:
    """Descriptive statistics over ``data``; Stata ``summarize``.

    Accepts a DataFrame, Series or array. ``variables`` selects columns; when
    omitted every column is reported. Missing values are excluded per variable,
    exactly as Stata's ``Obs`` column counts non-missing observations. With
    ``weights`` the statistics are weighted (``Obs`` becomes ``sum(w)``).

    Parameters
    ----------
    data : DataFrame, Series or array_like
        The data to summarize. A Series becomes one column; a 1-D array becomes
        one column named ``x1``; a 2-D array gets ``x1``, ``x2``, ... columns.
    variables : sequence of str or None, optional
        Column names to report; ``None`` includes every column.
    weights : array_like or None, optional
        Observation weights; must have one entry per row. Only finite, positive
        weights are used. ``fweight``-style replication inflates the statistics
        (``Obs`` = sum of weights).
    detail : bool, default=False
        Stata's ``, detail``: return a :class:`SummarizeDetail` block instead of
        the six-column table. Only ONE variable may be named in this mode
        (Stata prints one detail block per variable).

    Returns
    -------
    SummarizeTable or SummarizeDetail
        The six-column table (``detail=False``) or the single-variable detail
        block (``detail=True``). ``str()`` renders Stata's output.

    Raises
    ------
    KeyError
        A named variable is not in the data.
    ValueError
        ``detail=True`` with anything other than exactly one variable, or
        ``weights`` whose length differs from the number of rows.

    See Also
    --------
    SummarizeTable : The six-column result.
    SummarizeDetail : The detail result.
    westata.postestimation.summarize.estat_summarize : Estimation-sample variant
        (Stata ``estat summarize``).

    Notes
    -----
    Mirrors Stata's ``summarize`` (``[R] summarize``; ``summarize.sthlp``). The
    plain command had no entry point before (so ``summarize resid`` after
    ``predict`` could not be expressed). Values use Stata's ``%9.0g`` display:
    seven significant digits with no leading zero, so ``106.2666`` and
    ``29.61636`` appear with different decimal counts in the same table. Table
    geometry (71-character lines, pipe at column 13) was measured from captured
    StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        table = summarize(data, ["mpg", "weight"])  # Stata: summarize mpg weight
        detail = summarize(data, ["mpg"], detail=True)  # Stata: summarize mpg, detail
        print(table)
    """

    if isinstance(data, pd.Series):
        frame = data.to_frame()
    elif isinstance(data, pd.DataFrame):
        frame = data
    else:
        values = np.asarray(data, dtype=float)
        if values.ndim == 1:
            values = values.reshape(-1, 1)
        frame = pd.DataFrame(values, columns=[f"x{index + 1}" for index in range(values.shape[1])])

    names = list(variables) if variables is not None else list(frame.columns)
    weight_values = None
    if weights is not None:
        weight_values = np.asarray(weights, dtype=float).reshape(-1)
        if weight_values.size != len(frame):
            raise ValueError(
                f"summarize: {weight_values.size} weights for {len(frame)} rows"
            )

    rows: list[tuple[str, float, float, float, float, float]] = []
    for name in names:
        if name not in frame.columns:
            raise KeyError(f"summarize: column {name!r} not in the data")
        column = pd.to_numeric(frame[name], errors="coerce").to_numpy(dtype=float)
        keep = np.isfinite(column)
        if weight_values is not None:
            keep &= np.isfinite(weight_values) & (weight_values > 0.0)
        values = column[keep]
        if values.size == 0:
            rows.append((str(name), 0.0, float("nan"), float("nan"), float("nan"), float("nan")))
            continue
        if weight_values is None:
            count = float(values.size)
            mean = float(values.mean())
            deviation = float(values.std(ddof=1)) if values.size > 1 else 0.0
        else:
            weights_kept = weight_values[keep]
            total = float(weights_kept.sum())
            count = total
            mean = float((weights_kept * values).sum() / total)
            if total > 1.0:
                deviation = float(
                    np.sqrt((weights_kept * (values - mean) ** 2).sum() / (total - 1.0))
                )
            else:
                deviation = 0.0
        rows.append(
            (
                str(name),
                count,
                mean,
                deviation,
                float(values.min()),
                float(values.max()),
            )
        )
    if detail:
        # summarize, detail reports ONE variable at a time in Stata; with several named it prints a
        # block per variable. A single block is what the layout capture covers.
        if len(rows) != 1:
            raise ValueError(
                "summarize detail: pass exactly one variable; got "
                f"{len(rows)}"
            )
        name = rows[0][0]
        column = data[name] if isinstance(data, pd.DataFrame) else data
        return SummarizeDetail(str(name), np.asarray(column, dtype=float))
    return SummarizeTable(rows=rows)
