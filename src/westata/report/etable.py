"""Regression tables in the style of Stata's ``esttab`` / ``estout``.

The goal is a table you can paste into a paper: coefficients with significance
stars, standard errors underneath, and a block of fit statistics.  Output is a
pandas DataFrame by default (easy to ``to_latex()`` / ``to_csv()``), with
Markdown and LaTeX renderers for convenience.

Design choices that differ from ``esttab`` on purpose:

* Column labels default to ``(1)``, ``(2)``, ... like Stata, but a
  ``model_names`` argument lets you name them, which is what you actually want
  in a paper.
* Significance stars follow Stata's convention: ``*`` p<0.05, ``**`` p<0.01,
  ``***`` p<0.001.
* Statistics whose ``e()`` value is missing render as an empty cell rather than
  a misleading number.
"""

from __future__ import annotations

import pathlib
from typing import Any, Sequence

import numpy as np
import pandas as pd
from westata.results.stars import stars

__all__ = ["etable", "to_latex", "to_markdown"]

_DEFAULT_STATS: tuple[tuple[str, str], ...] = (
    ("N", "Observations"),
    ("r2", "R-squared"),
)


def _stars(pvalue: float) -> str:
    """esttab/etable default stars; delegate to results.stars (R6.1)."""

    return stars(pvalue)


def _format(value: float, digits: int) -> str:
    if value is None or not np.isfinite(value):
        return ""
    return f"{value:.{digits}f}"


def etable(
    results: Sequence[Any],
    *,
    model_names: Sequence[str] | None = None,
    digits: int = 3,
    se: bool = True,
    stars: bool = True,
    stats: Sequence[tuple[str, str]] | None = None,
    stats_digits: int = 3,
    keep: Sequence[str] | None = None,
    drop: Sequence[str] | None = None,
    show_param_names: bool = True,
    file: Any = None,
    caption: str = "",
    label: str = "",
) -> pd.DataFrame:
    """Build a publication-ready coefficient table from one or more fitted models.

    Mirrors Stata's ``esttab`` / ``estout``: coefficients with significance
    stars, standard errors in parentheses beneath each one, and a footer block
    of fit statistics. The result is a ``pandas.DataFrame`` that can be written
    onward; Stata writes such tables straight to a file with
    ``esttab ... using filename``.

    Parameters
    ----------
    results : Sequence[Any]
        Fitted westata results (any estimator), one per model column.
    model_names : Sequence[str] or None, default=None
        Column headers; defaults to ``(1)``, ``(2)``, ... like Stata's
        ``esttab`` numbering. Must match the number of results.
    digits : int, default=3
        Decimal places for coefficients and fit statistics.
    se : bool, default=True
        Put standard errors in parentheses beneath each coefficient, as in
        ``esttab, se``.
    stars : bool, default=True
        Append significance stars (``*`` p<0.05, ``**`` p<0.01,
        ``***`` p<0.001) to coefficients, matching Stata's default.
    stats : Sequence[tuple[str, str]] or None, default=None
        ``(e_key, label)`` pairs for the bottom statistics block. Defaults to
        ``Observations`` (``e(N)``) and ``R-squared`` (``e(r2)``).
    stats_digits : int, default=3
        Decimal places for non-integer statistics in that footer block.
    keep : Sequence[str] or None, default=None
        If given, only coefficients with these names appear, in first-model
        order.
    drop : Sequence[str] or None, default=None
        If given, coefficients with these names are omitted.
    show_param_names : bool, default=True
        Whether to print the parameter name in each row label; when False the
        coefficient labels are blank.
    file : Any, default=None
        Optional output path. When set, the table is also written using the
        format implied by the extension (``.csv``, ``.tsv``, ``.tex``, ``.md``,
        ``.html``), mirroring ``esttab ... using filename``; the DataFrame is
        still returned.
    caption : str, default=""
        Table caption, used only by the ``.tex`` / ``.md`` renderers via
        ``file``.
    label : str, default=""
        LaTeX label key, used only by the ``.tex`` renderer via ``file``.

    Returns
    -------
    pandas.DataFrame
        One row per coefficient (plus a following standard-error row when
        ``se=True``) and one row per footer statistic, with one column per
        model.

    Raises
    ------
    ValueError
        If ``results`` is empty, ``model_names`` does not match the results,
        or ``file`` has an unrecognised extension.
    KeyError
        If a ``keep`` name is absent from every model.

    See Also
    --------
    to_markdown : Render this table as Markdown.
    to_latex : Render this table as a LaTeX ``tabular``.
    westata.results.esttab.render_esttab : Stata's ``esttab`` text layout.

    Notes
    -----
    Column order follows first appearance across models, which is how Stata
    stacks stored estimates; missing ``e()`` values render as empty cells
    rather than misleading zeros.

    Examples
    --------
    >>> import westata as ws
    >>> m1 = ws.ols("y", "x1", data=df).fit()
    >>> m2 = ws.ols("y", "x1 x2", data=df).fit()
    >>> tab = ws.etable([m1, m2], model_names=["(1)", "(2)"], se=True)
    # Stata: esttab m1 m2, se r2 mtitle
    """

    results = list(results)
    if not results:
        raise ValueError("etable requires at least one result")

    names = (
        list(model_names)
        if model_names is not None
        else [f"({i + 1})" for i in range(len(results))]
    )
    if len(names) != len(results):
        raise ValueError(
            f"model_names has {len(names)} entries but there are "
            f"{len(results)} results"
        )

    # Row order: first appearance across models (Stata keeps model order).
    row_order: list[str] = []
    for res in results:
        for name in res.param_names:
            if name not in row_order:
                row_order.append(name)

    if keep is not None:
        keep_set = set(keep)
        missing = keep_set - set(row_order)
        if missing:
            raise KeyError(f"keep names not present in any model: {sorted(missing)}")
        row_order = [name for name in row_order if name in keep_set]
    if drop is not None:
        drop_set = set(drop)
        row_order = [name for name in row_order if name not in drop_set]

    blocks: list[dict[str, str]] = []
    index: list[str] = []

    for name in row_order:
        label = name if show_param_names else ""
        coefficient_row: dict[str, str] = {}
        se_row: dict[str, str] = {}
        for column, res in zip(names, results):
            if name in res.param_names and name in res.params.index:
                coef = float(res.params[name])
                pvalue = float(res.pvalues[name])
                text = _format(coef, digits)
                if stars:
                    text += _stars(pvalue)
                coefficient_row[column] = text
                if se:
                    se_row[column] = f"({_format(float(res.bse[name]), digits)})"
                else:
                    se_row[column] = ""
            else:
                coefficient_row[column] = ""
                se_row[column] = ""
        blocks.append(coefficient_row)
        index.append(label)
        if se:
            blocks.append(se_row)
            index.append("")

    for key, label in (stats or _DEFAULT_STATS):
        stat_row: dict[str, str] = {}
        for column, res in zip(names, results):
            value = res.e.get(key)
            if value is None:
                stat_row[column] = ""
                continue
            try:
                numeric = float(value)
            except (TypeError, ValueError):
                stat_row[column] = str(value)
                continue
            stat_row[column] = (
                f"{int(round(numeric)):,}" if key == "N" else _format(numeric, stats_digits)
            )
        blocks.append(stat_row)
        index.append(label)

    table = pd.DataFrame(blocks, index=pd.Index(index), columns=pd.Index(names))
    table.index.name = None

    if file is not None:
        # ``etable`` still RETURNS the DataFrame; writing is an additional side effect, so
        # a caller who passes ``file=`` can also keep inspecting the object. The format
        # follows the extension, because the alternative -- a ``format=`` argument that has
        # to agree with the filename -- is one more thing to get wrong:
        #   .csv / .tsv   the table itself, index included
        #   .tex          a LaTeX table via ``to_latex``
        #   .md           a Markdown table via ``to_markdown``
        #   .html         a DataFrame HTML table
        # Stata users reach for this because esttab/outreg2 write a file directly; having to
        # call a second function and remember its spelling was the gap WESTATA_GAPS.md
        # recorded.
        target = pathlib.Path(str(file))
        suffix = target.suffix.lower()
        if suffix in (".csv", ".tsv"):
            table.to_csv(target, sep="," if suffix == ".csv" else "\t")
        elif suffix == ".tex":
            target.write_text(
                to_latex(table, caption=caption or "", label=label or ""),
                encoding="utf-8",
            )
        elif suffix in (".md", ".markdown"):
            target.write_text(to_markdown(table, caption=caption or ""), encoding="utf-8")
        elif suffix in (".html", ".htm"):
            table.to_html(target)
        else:
            raise ValueError(
                f"etable(file=...): cannot tell the format from {target.name!r}; use a "
                ".csv, .tsv, .tex, .md or .html extension"
            )
    return table


def to_markdown(table: pd.DataFrame, *, caption: str = "") -> str:
    """Render an :func:`etable` result as a Markdown table.

    This is the in-memory counterpart of Stata's ``esttab ... using out.md``:
    it turns the DataFrame returned by :func:`etable` into a Markdown string.

    Parameters
    ----------
    table : pandas.DataFrame
        The table returned by :func:`etable`, with one column per model.
    caption : str, default=""
        Optional bold caption line printed above the table.

    Returns
    -------
    str
        The Markdown table, with a leading blank column for the row labels.

    Examples
    --------
    >>> md = ws.to_markdown(tab, caption="Regression results")
    # Stata: esttab m1 m2 using results.md, se r2
    """

    lines: list[str] = []
    if caption:
        lines.append(f"**{caption}**")
        lines.append("")
    header = "| " + " | ".join([""] + [str(c) for c in table.columns]) + " |"
    separator = "|" + "|".join([":---"] + ["---:"] * len(table.columns)) + "|"
    lines.append(header)
    lines.append(separator)
    for label, row in table.iterrows():
        cells = [str(label)] + [str(row[column]) for column in table.columns]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def to_latex(
    table: pd.DataFrame,
    *,
    caption: str = "",
    label: str = "",
    notes: str = "",
) -> str:
    """Render an :func:`etable` result as a LaTeX ``tabular``.

    Mirrors Stata's ``esttab ... using out.tex``: a floating table environment
    with an optional caption, label and footnote.

    Parameters
    ----------
    table : pandas.DataFrame
        The table returned by :func:`etable`, with one column per model.
    caption : str, default=""
        Caption text for the LaTeX table; omitted when empty.
    label : str, default=""
        LaTeX label key for cross-referencing; omitted when empty.
    notes : str, default=""
        Footnote text placed beneath the ``tabular`` in a small-font box.

    Returns
    -------
    str
        A complete LaTeX ``table`` environment as a string.

    Examples
    --------
    >>> tex = ws.to_latex(tab, caption="Results", label="tab:reg", notes="SE in parentheses")
    # Stata: esttab m1 m2 using results.tex, se r2
    """

    n_columns = len(table.columns)
    body: list[str] = []
    for row_label, row in table.iterrows():
        cells = " & ".join(str(row[column]) for column in table.columns)
        body.append(f"{row_label} & {cells} \\\\")

    lines = [
        "\\begin{table}[htbp]",
        "  \\centering",
    ]
    if caption:
        lines.append(f"  \\caption{{{caption}}}")
    if label:
        lines.append(f"  \\label{{{label}}}")
    lines.append("  \\begin{tabular}{l" + "r" * n_columns + "}")
    lines.append("    \\hline")
    lines.append(
        "     & " + " & ".join(f"({i + 1})" for i in range(n_columns)) + " \\\\"
    )
    lines.append("    \\hline")
    lines.extend(f"    {line}" for line in body)
    lines.append("    \\hline")
    lines.append("  \\end{tabular}")
    if notes:
        lines.append(f"  \\parbox{{\\linewidth}}{{\\footnotesize {notes}}}")
    lines.append("\\end{table}")
    return "\n".join(lines)
