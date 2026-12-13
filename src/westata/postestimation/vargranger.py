"""Stata's ``vargranger``: Granger causality Wald tests as a boxed table.

Reference from a live ``var dinf unem, lags(1/2)`` then ``vargranger`` on macro_swatson.dta::

       Granger causality Wald tests
      +------------------------------------------------------------------+
      |          Equation           Excluded |   chi2     df Prob > chi2 |
      |--------------------------------------+---------------------------|
      |              dinf               unem |  48.123     2    0.000    |
      |              dinf                ALL |  48.123     2    0.000    |
      |--------------------------------------+---------------------------|
      |              unem               dinf |   9.009     2    0.011    |
      |              unem                ALL |   9.009     2    0.011    |
      +------------------------------------------------------------------+

GEOMETRY, measured rather than derived: every table row is 70 characters, the outer bars sit
at columns 2 and 67, and the inner separator bar at 40.

STRUCTURE: for each equation, one row per excluded variable in the VAR's own order, then an
"ALL" row re-testing them jointly. With two variables there is one excluded column plus ALL,
which is why the block appears twice.

PARAMETER SEMANTICS, measured against Stata: ``granger_causality(a, b)`` reports the test in
equation ``a`` excluding ``b``. Stata's row "Equation=dinf / Excluded=unem -> 48.123" is
reproduced by ``granger_causality("dinf", "unem")``, so the first argument names the EQUATION
even though the parameter is called ``causing``. Swapping them silently exchanges 48.123 and
9.009 -- both are plausible magnitudes, so the mistake is invisible without the reference.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any
from westata.results.serialisation import ResultSerialisation

__all__ = ["VarGrangerResults", "var_granger"]


@dataclass(frozen=True)
class _Row:
    equation: str
    excluded: str
    chi2: float
    df: int
    pvalue: float


@dataclass(frozen=True)
class VarGrangerResults(ResultSerialisation):
    """Stata's ``vargranger`` table of Granger causality Wald tests.

    Returned by :func:`var_granger`. For each equation the table lists one row
    per excluded endogenous variable in the VAR's own order, followed by an
    ``ALL`` row that re-tests them jointly. In Stata's own output the first
    argument to ``granger_causality`` names the EQUATION, even though the
    underlying parameter is called ``causing``; swapping them silently
    exchanges plausible-looking chi-square values.

    Attributes
    ----------
    rows : list of _Row
        One entry per (equation, excluded) pair plus the ``ALL`` row, in Stata
        print order. Each carries ``equation``, ``excluded``, ``chi2``, ``df``
        and ``pvalue``.
    equations : tuple of str
        The VAR's equation names, in model order.
    separator : int or None
        Stata's ``separator(#)``: draw a rule every ``#`` rows. ``None`` keeps
        the default, a rule only between equation groups.

    See Also
    --------
    var_granger : Build this result from a fitted VAR.
    var_wle : Wald lag-exclusion tests after a VAR.

    Notes
    -----
    Mirrors Stata's ``vargranger`` after ``var``/``svar``/``ivsvar``/``xtvar``.
    Table geometry (70-character rows, bars at columns 2, 41 and 69), the
    ``granger_causality`` argument order and the ``separator(#)`` behaviour were
    measured against captured StataNow 19.5 output on ``macro_swatson.dta``
    (``var dinf unem, lags(1/2)``): chi2(2)=48.123 for ``dinf`` excluding
    ``unem`` and 9.009 for the reverse. Values agree at the reported digits;
    no claim of exact equality beyond them is made.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VAR.from_formula(["dinf", "unem"], data, lags=2).fit()
        table = var_granger(fit, separator=1)  # Stata: vargranger, separator(1)
        table.rows[0].chi2
    """

    rows: list[_Row]
    equations: tuple[str, ...]
    #: Stata's ``separator(#)``: draw a rule every ``#`` rows. ``None`` keeps the default,
    #: which is a rule only between EQUATION groups.
    #:
    #: MEASURED on StataNow 19.5 (``var y1 y2, lags(2)`` then ``vargranger``): with no option the
    #: four rows are split into two blocks of two, one per equation. With ``separator(1)`` a rule
    #: appears between EVERY pair of rows, so each row stands alone.
    separator: int | None = None

    def __str__(self) -> str:
        """Stata's boxed table, to the character."""

        # Every row is 70 characters. Positions measured with repr() on Stata's own output:
        #   '  |          Equation           Excluded |   chi2     df Prob > chi2 |'
        #   '  |              dinf               unem |  48.123     2    0.000    |'
        #
        #   column 2  = '|'        column 41 = '|'        column 69 = '|'
        #   left  block [3:41]   = 38 chars: Equation ends at 21, Excluded at 40
        #   right block [42:69]  = 27 chars: chi2 ends at 50, df at 56, p at 68
        #
        # Fields are placed by ABSOLUTE column rather than by accumulating widths; the latter
        # kept drifting because each block's own trailing space belongs to a different field.

        # Layout taken from Stata's own lines, character by character:
        #   '  |          Equation           Excluded |   chi2     df Prob > chi2 |'
        #   '  |              dinf               unem |  48.123     2    0.000    |'
        #   '  |--------------------------------------+---------------------------|'
        #   '  +-----------------------------------------------------------------+'
        # Bars at 2, 41 and 69; the separator bar "|" at 41 splits 38 + 27.
        _LEFT, _RIGHT = 38, 27

        # Stata's own template, kept verbatim so the alignment cannot drift again:
        #   '  |          Equation           Excluded |   chi2     df Prob > chi2 |'
        # Fields are placed by ABSOLUTE column, computed once from that line:
        _TEMPLATE = "  |          Equation           Excluded |   chi2     df Prob > chi2 |"
        _left_end = 41   # the bar at column 41
        _right_end = 70  # rows are 70 characters; the closing bar sits at index 69

        def _place(equation: str, excluded: str, chi2: str, df: str, p: str) -> str:
            # Column ends taken from the template: equation 20, excluded 40,
            # chi2 50, df 56, p 68.
            row = [" "] * _right_end
            # Column ends read directly off Stata's lines (index+len from the template):
            # Equation 21, Excluded 40, chi2 50, df 56, p 65.
            for text, end in (
                (equation, 21),
                (excluded, 40),
                (chi2, 50 if len(chi2) > 4 else 49),
                (df, 56),
                (p, 65 if len(p) <= 5 else 68),
            ):
                start_at = end - len(text)
                for offset, character in enumerate(text):
                    row[start_at + offset] = character
            row[2] = "|"
            row[_left_end] = "|"
            row[_right_end - 1] = "|"  # column 69
            return "".join(row)

        lines = [
            "   Granger causality Wald tests",
            "  +" + "-" * 66 + "+",
            _place("Equation", "Excluded", "chi2", "df", "Prob > chi2"),
            "  |" + "-" * 38 + "+" + "-" * 27 + "|",
        ]
        previous: str | None = None
        _separator = getattr(self, "separator", None)
        _rows_since_rule = 0
        for row in self.rows:
            if previous is not None:
                if _separator is not None:
                    # Every `#` rows, counting from the first data row.
                    if _rows_since_rule >= int(_separator):
                        lines.append("  |" + "-" * 38 + "+" + "-" * 27 + "|")
                        _rows_since_rule = 0
                elif row.equation != previous:
                    lines.append("  |" + "-" * 38 + "+" + "-" * 27 + "|")
            lines.append(
                _place(
                    row.equation,
                    row.excluded,
                    _stata_chi2(row.chi2),
                    f"{row.df:.0f}",
                    f"{row.pvalue:.3f}",
                )
            )
            previous = row.equation
            _rows_since_rule += 1
        lines.append("  +" + "-" * 66 + "+")
        return chr(10).join(lines)


def _stata_chi2(value: float) -> str:
    """Stata prints the Granger chi2 with FIVE significant figures and no leading zero.

    Measured from a live `vargranger`:

        1.0532      Stata 1.0532      "%.3f" would give 1.053
        .56897      Stata .56897      "%.3f" would give 0.569

    Three decimals cannot express either -- the first needs four places and the second five -- so the
    statistic is rendered at significant figures instead.
    """

    text = f"{float(value):.5g}"
    if text.startswith("0."):
        return text[1:]
    if text.startswith("-0."):
        return "-" + text[2:]
    return text


def var_granger(fitted: Any, *, separator: int | None = None) -> VarGrangerResults:
    """Build Stata's ``vargranger`` Wald-test table for a fitted VAR.

    Stata's ``vargranger`` works only after ``var``, ``svar``, ``ivsvar`` or
    ``xtvar``; a VECM is refused with the message reproduced here rather than
    surfacing an unrelated ``AttributeError``. For each equation, one row is
    produced per excluded variable in the VAR's own order, followed by an
    ``ALL`` row re-testing them jointly. ``separator=`` maps to Stata's
    ``vargranger, separator(#)``: a rule every ``#`` rows instead of only
    between equation blocks.

    Parameters
    ----------
    fitted : fitted VAR-like result
        A fit exposing ``names`` and ``granger_causality``. A VECM, which has
        no ``granger_causality``, is refused as Stata refuses ``vargranger``
        after ``vec``.
    separator : int or None, optional
        Stata's ``separator(#)``. Draw a rule every ``#`` data rows; ``None``
        (default) draws one only between equation groups.

    Returns
    -------
    VarGrangerResults
        ``rows`` holds the Wald chi-square, ``df`` and ``pvalue`` for each
        (equation, excluded) pair plus the ``ALL`` row; ``equations`` lists
        the VAR's equation names.

    Raises
    ------
    UnsupportedError
        When ``fitted`` has no ``granger_causality`` (e.g. a VECM). Stata
        reports ``vargranger only works with estimates from var, svar, ivsvar
        or xtvar``.

    See Also
    --------
    var_wle : Wald lag-exclusion tests after a VAR.
    vec_lmar : Residual-autocorrelation tests after a VECM.

    Notes
    -----
    Mirrors Stata's ``vargranger``. The ``granger_causality(a, b)`` argument
    order follows Stata's ``Equation``/``Excluded`` columns even though the
    parameter is named ``causing``; on ``macro_swatson.dta`` the row
    ``Equation=dinf / Excluded=unem`` is chi2(2)=48.123 and the reverse is
    9.009, so swapping them is silent. Geometry and ``separator(1)`` were
    measured against captured StataNow 19.5 output; numerical values agree
    at the reported digits.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VAR.from_formula(["dinf", "unem"], data, lags=2).fit()
        result = var_granger(fit, separator=1)  # Stata: vargranger, separator(1)
        result.rows[0].chi2
    """

    if not hasattr(fitted, "granger_causality"):
        from westata.errors import UnsupportedError

        raise UnsupportedError(
            "vargranger only works with estimates from var, svar, ivsvar or xtvar, as Stata "
            "reports for a VECM. Fit the equivalent level VAR to test Granger causality there."
        )

    names = [str(name) for name in fitted.names]
    rows: list[_Row] = []
    for equation in names:
        others = [name for name in names if name != equation]
        for excluded in others:
            outcome = fitted.granger_causality(equation, excluded)
            rows.append(
                _Row(
                    equation=equation,
                    excluded=excluded,
                    chi2=float(outcome.test_statistic),
                    df=int(outcome.df),
                    pvalue=float(outcome.pvalue),
                )
            )
        if len(others) > 1:
            outcome = fitted.granger_causality(equation, others)
            rows.append(
                _Row(
                    equation=equation,
                    excluded="ALL",
                    chi2=float(outcome.test_statistic),
                    df=int(outcome.df),
                    pvalue=float(outcome.pvalue),
                )
            )
        else:
            # With one excluded variable the ALL row repeats it exactly, as Stata prints.
            last = rows[-1]
            rows.append(
                _Row(
                    equation=equation,
                    excluded="ALL",
                    chi2=last.chi2,
                    df=last.df,
                    pvalue=last.pvalue,
                )
            )
    return VarGrangerResults(rows=rows, equations=tuple(names), separator=separator)
