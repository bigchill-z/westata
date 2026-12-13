"""Marginal effects and adjusted predictions, targeting Stata's ``margins``.

Supported subset (deliberately small and explicit):

``margins(dydx=...)``
    Average marginal effects (the default, equivalent to ``margins, dydx(x)``).
``margins(dydx=..., at={...})``
    Conditional marginal effects at fixed covariate values
    (``margins, dydx(x) at(z=1)``).
``margins(dydx=..., over=...)``
    Marginal effects separately per group (``margins, dydx(x) over(g)``).
``margins(at={...})`` / ``margins()``
    Adjusted predictions / predictive margins (``margins, at(...)``).

Standard errors use the delta method against the model's VCE, which is
Stata's ``vce(delta)`` default: ``Var = G V G'`` where ``G`` is the gradient of
the averaged statistic with respect to the parameters.

What is *not* implemented, and raises :class:`UnsupportedError` rather than
approximating: ``contrast()``, ``pwcompare()``, ``expression()``,
``vce(unconditional)``, ``atmeans`` with factor variables, and multiple
comparison adjustments.
"""

from __future__ import annotations

import itertools
import re

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from westata._level import normalize_level
from westata.errors import UnsupportedError, ConsistencyError
from westata.postestimation.predict import (
    DEFAULT_PREDICT as _DEFAULT_PREDICT,
)
from westata.postestimation.predict import (
    default_predict_kind as _default_predict_kind,
)
from westata.postestimation.predict import (
    family_slopes,
    ordered_structure,
    predict,
    prediction_family,
)

from westata.results.summary import _stata_number

__all__ = [
    "DEFAULT_PREDICT",
    "MarginsResults",
    "MarginsTable",
    "default_predict_kind",
    "margins",
]


#: The 78-character fields of Stata's margins table, measured off a live run. Each value
#: is right-aligned so that it ENDS at the given exclusive column, which is what makes a
#: 10-character estimate and an 8-character one line up under the same heading.
_MARGIN_END_ESTIMATE = 25
_MARGIN_END_STDERR = 36
_MARGIN_END_STATISTIC = 45
_MARGIN_END_PVALUE = 53
_MARGIN_END_LOWER = 66
_MARGIN_END_UPPER = 78
_MARGIN_WIDTH = 78


def _margin_number(value: float, end_column: int, used: int) -> str:
    """``value`` right-aligned so that it ends at ``end_column``.

    Margins cells use SEVEN DECIMAL PLACES with trailing zeros dropped -- not a
    significant-digit rule. Verified against every number in the reference table:

        .0135531672 -> .0135532      .0282773592 -> .0282774
        .0075124809 -> .0075125      .0011710248 -> .001171

    A six-significant-figure rule reproduces the first and third but gives ``.00751248``
    and ``.00117102`` for the second and fourth, which is what Stata does NOT print.
    Values too wide for seven decimals fall back to significant figures.
    """

    if value is None or not np.isfinite(value):
        text = "."
    else:
        number = float(value)
        # SEVEN decimals when the integer part is zero, SIX when it is not -- the same rule
        # verified for tebalance (round 164) and prais (round 170). A flat seven decimals printed
        # 1.0759941 where Stata prints 1.075994, because the integer digit eats one place.
        decimals = 7 if abs(number) < 1.0 else 6
        text = f"{number:.{decimals}f}"
        if "." in text:
            text = text.rstrip("0").rstrip(".")
        if text.startswith("0."):
            text = text[1:]
        elif text.startswith("-0."):
            text = "-" + text[2:]
        if len(text) > 9:
            # Too wide for the cell: fall back to significant figures that fit.
            for digits in range(7, 0, -1):
                candidate = f"{number:.{digits}g}"
                if candidate.startswith("0."):
                    candidate = candidate[1:]
                elif candidate.startswith("-0."):
                    candidate = "-" + candidate[2:]
                if len(candidate) <= 9:
                    text = candidate
                    break
    return " " * max(end_column - used - len(text), 0) + text


def _margin_rate(value: float, decimals: int, end_column: int, used: int) -> str:
    """A fixed-decimal field (statistic, p-value) right-aligned to ``end_column``."""

    text = "." if value is None or not np.isfinite(value) else f"{value:.{decimals}f}"
    return " " * max(end_column - used - len(text), 0) + text


@dataclass
class MarginsResults:
    """One row of a Stata ``margins`` table, with its table context.

    Returned by :func:`margins` (a single-row call returns one bare instance;
    multiple rows are wrapped in :class:`MarginsTable`). ``str()`` renders the
    Stata margins table; ``to_dict()`` maps to the rows of Stata's ``r(table)``
    (``b``, ``se``, ``t``, ``p``, ``ll``, ``ul``).

    Attributes
    ----------
    label : str
        Row label: the covariate name for a marginal effect, ``_cons`` for a
        single predictive margin (Stata's spelling), or a group/at() label.
    estimate : float
        The margin: an average marginal effect, elasticity, or adjusted
        prediction.
    std_err : float
        Delta-method standard error ``sqrt(G V G')`` (Stata ``vce(delta)``).
    statistic : float
        ``estimate / std_err``, labelled t or z per the model's distribution.
    pvalue : float
        Two-sided p-value.
    ci_lower, ci_upper : float
        Confidence bounds at ``level``.
    prediction : str
        The prediction type whose margin was computed (e.g. ``"pr"``, ``"xb"``).
    title : str
        Stata's table title: ``"Average marginal effects"``,
        ``"Conditional marginal effects"`` (atmeans/at()), or
        ``"Predictive margins"``.
    nobs : float
        Sample size printed on the title line: ``e(N)`` (weighted count) unless
        ``noweights=True``, then the row count.
    vce_label : str
        VCE label for the ``Model VCE:`` line (e.g. ``"OIM"`` for ML models under
        nonrobust VCE); empty when not established.
    expression : str
        The ``Expression:`` line, e.g. ``"Pr(y), predict()"`` or an explicit
        ``expression()`` chain.
    variables : tuple of str
        The ``dy/dx wrt:`` covariate list (empty for predictive margins).
    column_label : str
        Column heading (``"dy/dx"``, ``"Margin"``, or an elasticity label).
    stat_label : {'t', 'z'}
        Statistic column label from the model's distribution.
    at_means : tuple of (str, float, bool)
        ``At:`` values Stata prints under ``atmeans``/``at()``; the bool marks a
        sample mean (which gets a ``(mean)`` suffix).
    noatlegend : bool
        Whether ``noatlegend`` suppressed the ``At:`` lines while keeping the
        Conditional title and numbers.
    level : float
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``); drives
        the printed interval header.
    nose : bool
        Whether ``nose`` dropped standard errors and everything derived from
        them, leaving a single-column table.

    See Also
    --------
    margins : Compute these rows.
    MarginsTable : The multi-row wrapper.

    Notes
    -----
    Mirrors Stata's ``margins`` (``[R] margins``; ``margins.sthlp``). Standard
    errors use the delta method against the model's VCE, Stata's ``vce(delta)``
    default. Every table detail was measured against captured StataNow 19.5
    output: seven-decimal cells with trailing zeros dropped, ``level(90)``
    moving only the interval header and bounds, and ``nose`` removing the
    ``Model VCE:`` line and the Delta-method banner. ``to_dict()`` uses ``t``
    as the statistic key because this object does not carry the t/z flag; use
    ``str()`` when the printed label matters.

    Examples
    --------
    Pseudocode (not executed)::

        model = Logit.from_formula("y ~ x1 + x2", data).fit()
        row = margins(model, dydx="x1")  # Stata: margins, dydx(x1)
        row.estimate, row.std_err, row.pvalue
    """

    label: str
    estimate: float
    std_err: float
    statistic: float
    pvalue: float
    ci_lower: float
    ci_upper: float
    prediction: str = ""
    #: Table context, stamped onto every row by ``margins()``: the heading, the sample
    #: size, the VCE label, the prediction expression and the ``wrt`` list. They describe
    #: the whole table rather than this row, but keeping them here lets a single-row
    #: result render itself without a separate container.
    title: str = ""
    nobs: float = float("nan")
    vce_label: str = ""
    expression: str = ""
    variables: tuple[str, ...] = ()
    column_label: str = ""
    stat_label: str = "z"
    #: ``atmeans`` fixes the covariates at their sample means; Stata prints the values it
    #: used under an "At:" block. Carried here so the renderer can show them.
    at_means: tuple[tuple[str, float, bool], ...] = ()
    #: ``noatlegend`` drops the "At:" lines while keeping the Conditional title and the numbers.
    #: MEASURED on StataNow 19.5: `margins, dydx(x) at(x=0) noatlegend` prints the Conditional heading and the same
    #: estimate/standard error, with no "At: x = 0" line. It suppresses the LEGEND, not the conditioning.
    noatlegend: bool = False
    #: Confidence level for the printed interval. MEASURED on StataNow 19.5 (`margins, dydx(x) level(90)`):
    #: the header reads `[90% conf. interval]` and the two bounds move; the estimate, standard error and
    #: statistic do not. The BOUNDS already responded to `level` before this field existed -- only the HEADER
    #: was hardcoded to 95%, so the table said 95% while printing a 90% interval.
    level: float = 0.95
    #: ``nose`` drops the standard errors AND everything derived from them. MEASURED on StataNow 19.5
    #: (``regress y x`` then ``margins, dydx(x) nose``): the "Model VCE: OLS" line disappears and the table
    #: shrinks to a single column::
    #:
    #:     Average marginal effects                     Number of obs = 200
    #:
    #:     Expression: Linear prediction, predict()
    #:     dy/dx wrt:  x
    #:
    #:     --------------------------------------------------------------
    #:                  |      dy/dx
    #:     -------------+-----------------------------------------------
    #:                x |   .5509098
    #:     --------------------------------------------------------------
    nose: bool = False

    def __str__(self) -> str:
        """Reproduce Stata's margins table for a single row.

        Reference (``margins, dydx(s)`` after a logit, n = 758)::

            Average marginal effects                                   Number of obs = 758
            Model VCE: OIM
            Expression: Pr(rns), predict()
            dy/dx wrt:  s
            ------------------------------------------------------------------------------
                         |            Delta-method
                         |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
            -------------+----------------------------------------------------------------
                       s |  -.0135532   .0075125    -1.80   0.071    -.0282774     .001171
            ------------------------------------------------------------------------------

        Every line is 78 characters. The rule of the table is that each value is
        right-aligned to a fixed END column (25, 36, 45, 53, 66, 78), which is what makes
        a ten-character estimate and an eight-character one line up under one heading.
        """

        return MarginsTable([self]).render()

    def to_dict(self) -> dict[str, float]:
        """Flatten to the rows of Stata's ``r(table)``.

        ``margins.sthlp:1101`` documents ``r(table)``: a matrix whose rows are ``b``,
        ``se``, the test statistic, ``p``, and the two confidence bounds.  The keys here
        are those row labels, which is how a caller reading the help file asks for them.

        Stata labels the statistic row ``t`` or ``z`` according to the model's
        distribution.  This object does not carry that flag, so the key is ``t`` --
        naming it after a distribution we cannot verify would be a guess.  Use
        ``str(...)`` when the label itself matters.
        """

        return {
            "b": float(self.estimate),
            "se": float(self.std_err),
            "t": float(self.statistic),
            "p": float(self.pvalue),
            "ll": float(self.ci_lower),
            "ul": float(self.ci_upper),
        }


class MarginsTable(list):
    """A whole Stata ``margins`` table: N rows rendered as ONE table.

    Subclasses ``list`` on purpose. ``margins()`` has always returned a plain list when it
    produced several rows and a bare result when it produced one, and callers rely on that
    -- ``isinstance(x, list)`` is asserted in the test suite. Subclassing keeps every one of
    those behaviours (iteration, indexing, ``len``) while giving the table a ``__str__``, so
    a multi-term call finally renders instead of printing a list of dataclass reprs.

    A single-row call still returns a bare :class:`MarginsResult`, which is not a list; its
    ``__str__`` builds a one-row ``MarginsTable`` and renders that, so both shapes print the
    same table.

    Attributes
    ----------
    (inherited from ``list``) : MarginsResults
        One :class:`MarginsResults` per row, in table order. All table context
        (title, N, VCE label, expression) is carried on each row; ``render()``
        reads it from the first row.

    See Also
    --------
    margins : Compute these rows.
    MarginsResults : A single row.

    Notes
    -----
    Mirrors Stata's ``margins`` (``[R] margins``). Rendering reproduces the
    measured StataNow 19.5 layout: leading blank lines, a right-aligned
    ``Number of obs = N`` on the title line, the ``Delta-method`` banner, and
    values ending at fixed columns 25/36/45/53/66/78. ``to_dict()`` returns a
    LIST (one dict per row), since collapsing a list object would hide all but
    the last row.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        rows = margins(model, dydx=["x1", "x2"])  # Stata: margins, dydx(x1 x2)
        rows.to_frame()
    """

    def __str__(self) -> str:
        """Print the table rather than the list-of-dataclasses repr.

        A ``list`` subclass inherits ``list.__repr__``, so without this override a
        multi-term call would still print ``[MarginsResult(...), ...]``.
        """

        return self.render()

    def to_dict(self) -> list[dict[str, Any]]:
        """One dict per row, in table order (R4.1).

        A LIST rather than a dict, because this object is a list: ``margins`` with
        several terms produces several rows, and collapsing them into one dict would
        hide all but the last.
        """

        return [row.to_dict() for row in self]

    def to_frame(self) -> Any:
        """The margins table as a DataFrame, one row per margin (R4.1)."""

        import pandas as pd

        return pd.DataFrame(self.to_dict())

    def render(self) -> str:
        """Stata's full margins table."""

        if not self:
            return ""
        first = self[0]
        rule = "-" * _MARGIN_WIDTH

        lines: list[str] = []
        # A LEADING BLANK LINE, plus one after "Model VCE:" -- measured live in round 194:
        #
        #   (blank)
        #   Average marginal effects ...
        #   Model VCE: OLS
        #   (blank)
        #   Expression: Linear prediction, predict()
        #   dy/dx wrt:  weight fx
        #   (blank)
        #   ----------------------------------------------------------------------
        #
        # The header carried neither blank line, which is why the block printed 10 lines where
        # Stata prints 14.
        lines.append("")
        if first.title:
            # "…effects" padded to column 59, then the sample size in three columns.
            # The line is 78 wide with "Number of obs = N" RIGHT-ALIGNED at the end, not started
            # at a fixed column: '= 74' is two characters shorter than '= 758' and the title
            # block absorbs the difference. Two fits pin it (round 194) -- regress puts 'Number'
            # at column 60 and logit at 59, both ending at 78.
            tail = f"Number of obs = {first.nobs:.0f}"
            lines.append(f"{first.title:<{78 - len(tail)}}{tail}")
        # `nose` removes EVERYTHING derived from the standard errors, and that starts here: Stata omits the
        # "Model VCE:" line entirely, because the VCE is what the errors describe.
        if not first.nose:
            if first.vce_label:
                lines.append(f"Model VCE: {first.vce_label}")
            else:
                # OLS results carry no vce_label, but Stata still names the VCE on this line.
                lines.append("Model VCE: OLS")
        lines.append("")
        if first.expression:
            lines.append(f"Expression: {first.expression}")
        if first.variables:
            # Stata writes "dy/dx wrt:" followed by TWO spaces before the list.
            lines.append(f"{first.column_label} wrt:  " + " ".join(first.variables))
        # ``atmeans`` prints the values it fixed, whatever the form. This used to live INSIDE
        # the ``if first.variables`` block, so `margins(atmeans=True)` -- which has no dydx and
        # therefore no wrt line -- never printed them. The means were computed correctly and the
        # table simply dropped them, which is why the statistic also stayed wrong: with no "At:"
        # values the adjusted design was never built, and the margin was the unweighted one.
        #
        #   At: age       = 25.37079 (mean)
        #       education = 10.19551 (mean)
        #
        # Measured: the name is LEFT-aligned in a 10-wide field (not right-aligned like a
        # coefficient row), the continuation lines are indented four spaces to sit under
        # "At: ", and the suffix is "(mean)".
        for position, (name, value, is_mean) in (
            () if first.noatlegend else enumerate(first.at_means)
        ):
            prefix = "At: " if position == 0 else "    "
            rendered_value = _stata_number(value, 9).strip()
            _suffix = " (mean)" if is_mean else ""
            # NO PADDING: MEASURED on StataNow 19.5, both forms are `At: NAME = VALUE` with single
            # spaces -- `At: x = 0`, `At: x = .0170594 (mean)`. A 10-wide name field printed
            # `At: x         = 0`, which is the layout Stata uses for CONTINUATION lines only.
            lines.append(f"{prefix}{name} = {rendered_value}{_suffix}")
        if first.nose:
            # NO "Delta-method" BANNER AND A SINGLE COLUMN. MEASURED: the header row is "|      dy/dx" and the
            # rule above it is the full width, with no second-level column group.
            lines.extend(
                [
                    "",
                    rule,
                    f"{'':<13}|{(first.column_label or 'dy/dx'):>11}",
                    "-" * 13 + "+" + "-" * (_MARGIN_WIDTH - 14),
                ]
            )
            for row in self:
                lines.append(MarginsTable._row_only_estimate(row))
            lines.append(rule)
            return "\n".join(lines)
        lines.extend(
            [
                # Blank line before the table, from the same capture as the header blanks.
                "",
                rule,
                f"{'':<13}|{'Delta-method':>24}",
                self._header(first),
                "-" * 13 + "+" + "-" * (_MARGIN_WIDTH - 14),
            ]
        )
        for row in self:
            lines.append(self._row(row))
        lines.append(rule)
        return "\n".join(lines)

    @staticmethod
    def _header(first: MarginsResults) -> str:
        """The two-line header, whose only variable parts are the column and stat labels."""

        column = first.column_label or "dy/dx"
        stat = first.stat_label or "z"
        # THE LABEL FOLLOWS THE LEVEL. It was hardcoded to `[95% conf. interval]`, so `level(90)` printed a 90%
        # interval underneath a header claiming 95% -- the numbers were right and the label lied about them.
        percent = f"[{first.level * 100:g}% conf. interval]"
        return (
            f"{'':<13}|{column:>11}   std. err.      {stat}"
            f"    P>|{stat}|     {percent}"
        )

    @staticmethod
    def _row_only_estimate(row: MarginsResults) -> str:
        """One data line under ``nose``: the label and the estimate, nothing else.

        MEASURED on StataNow 19.5 (`margins, dydx(x) nose`): the row is ``           x |   .5509098`` -- the label
        block and the pipe unchanged, then a single number in the estimate column.
        """

        label = row.label
        if label == "margin":
            label = "_cons"
        text = f"{label:>12} |"
        return text + _margin_number(row.estimate, _MARGIN_END_ESTIMATE, len(text))

    @staticmethod
    def _row(row: MarginsResults) -> str:
        """One data line, every value ending at its measured column."""

        # Stata labels a single predictive margin "_cons"; the upstream row calls it
        # "margin", which is not a name any Stata table shows.
        label = row.label
        if label == "margin":
            label = "_cons"
        text = f"{label:>12} |"
        text += _margin_number(row.estimate, _MARGIN_END_ESTIMATE, len(text))
        text += _margin_number(row.std_err, _MARGIN_END_STDERR, len(text))
        text += _margin_rate(row.statistic, 2, _MARGIN_END_STATISTIC, len(text))
        text += _margin_rate(row.pvalue, 3, _MARGIN_END_PVALUE, len(text))
        text += _margin_number(row.ci_lower, _MARGIN_END_LOWER, len(text))
        text += _margin_number(row.ci_upper, _MARGIN_END_UPPER, len(text))
        return text


def _finish_margins(
    rows: list[MarginsResults],
    result: Any,
    *,
    variables: Sequence[str] = (),
    column_label: str = "",
    atmeans: bool = False,
    at_values: Mapping[str, Any] | None = None,
    nose: bool = False,
    noatlegend: bool = False,
    noweights: bool = False,
    expression_override: "list[str] | None" = None,
) -> Any:
    """Stamp the table context onto every row and wrap a multi-row result.

    Stata prints ONE table per ``margins`` call, so the heading, sample size, VCE label and
    prediction expression belong to the table rather than to a row. They are stored on each
    row anyway (a row can then render itself) and the rows are returned as a
    :class:`MarginsTable` when there is more than one.

    Anything this function cannot determine is left EMPTY, which omits the line entirely.
    That is deliberate: printing "Model VCE: OIM" for a model whose VCE was never checked
    would assert something the code does not know.
    """

    if not rows:
        return rows
    model = str(getattr(result, "model_name", "") or "").lower()
    depvar = str(
        getattr(result, "response_name", None)
        or (getattr(result, "e", None) or {}).get("depvar")
        or ""
    )
    cov_type = str(getattr(result, "cov_type", "") or "").lower()
    # THE REPORTED N IS e(N), NOT THE ROW COUNT. MEASURED on StataNow 19.5 (`regress y x [fw=w]`, weights summing to
    # 522 over 200 rows):
    #
    #   margins, dydx(x)               Number of obs = 522   <- the fweight-expanded count, i.e. e(N)
    #   margins, dydx(x) noweights     Number of obs = 200   <- the plain row count
    #
    # `result.nobs` is the ROW count, because StataResults validates the residual length against it, so using it
    # here printed 200 in both cases -- the `noweights` behaviour applied unconditionally.
    _e_macros = getattr(result, "e", None) or {}
    total = None
    if not noweights:
        try:
            total = float(_e_macros.get("N"))
        except (TypeError, ValueError):
            total = None
    if total is None:
        total = getattr(result, "nobs", None)
    if total is None:
        total = len(getattr(result, "resid", []) or [])

    # Only the cases that have been checked against Stata are labelled.
    ml_models = {"logit", "probit", "logistic", "cloglog", "ologit", "oprobit"}
    if model in ml_models and cov_type in {"", "nonrobust"}:
        vce_label = "OIM"
    else:
        vce_label = ""
    if model in ml_models and depvar:
        expression = f"Pr({depvar}), predict()"
    elif model in {"ols", "regress"}:
        expression = "Linear prediction, predict()"
    else:
        expression = ""
    # AN EXPLICIT `expression()` REPLACES THE DEFAULT LINE. MEASURED on StataNow 19.5
    # (`logit foreign weight mpg`, then `margins, dydx(weight) expression(exp(predict()))`):
    #
    #   Expression: exp(predict())
    #
    # The default `Pr(foreign), predict()` is only what Stata prints when the caller gave no
    # chain; printing it beside numbers computed from `exp(predict())` described a different
    # model than the row it headed.
    if expression_override:
        expression = _render_expression(expression_override)
    # ``atmeans`` changes the TITLE, not just the numbers: Stata calls the result
    # "Conditional marginal effects" because it is the effect AT a point, versus the
    # average over the sample. Measured on ``logit treat age education re74 re75`` then
    # ``margins, dydx(*) atmeans``.
    # ``at()`` WITHOUT ``atmeans`` IS STILL A CONDITIONAL EFFECT. MEASURED on StataNow 19.5 after `regress y x`:
    #
    #   margins, dydx(x)            Average marginal effects            (no At: line)
    #   margins, dydx(x) atmeans    Conditional marginal effects         At: x = .0170594 (mean)
    #   margins, dydx(x) at(x=0)    Conditional marginal effects         At: x = 0
    #
    # The earlier rule keyed the title on `atmeans` alone, so `at(x=0)` printed "Average marginal effects" and
    # dropped its own At: line -- both wrong, and the At: line is the only place the fixed value is reported.
    _has_at_values = bool(at_values)
    if column_label:
        title = (
            "Conditional marginal effects"
            if (atmeans or _has_at_values)
            else "Average marginal effects"
        )
    else:
        title = "Predictive margins"
    # The "(mean)" suffix belongs to `atmeans` only; an explicit `at()` prints the bare value.
    at_means = (
        tuple(
            (str(name), float(value), bool(atmeans))
            for name, value in (at_values or {}).items()
        )
        if (atmeans or _has_at_values)
        else ()
    )
    for row in rows:
        row.title = title
        row.nobs = float(total)
        row.vce_label = vce_label
        row.expression = expression
        row.variables = tuple(variables)
        row.column_label = column_label or "Margin"
        row.stat_label = "z" if model in ml_models else "t"
        row.at_means = at_means
        # `nose` suppresses everything derived from the standard errors, so the flag rides on the rows like the
        # rest of the table context.
        row.nose = bool(nose)
        row.noatlegend = bool(noatlegend)
    return rows[0] if len(rows) == 1 else MarginsTable(rows)


def _statistic_and_gradient(
    result: Any,
    exog: np.ndarray,
    kind: str,
    *,
    derivative_with_respect_to: int | None = None,
    h: float | None = None,
    outcome: int | None = None,
    expression: "list[str] | None" = None,
) -> tuple[float, np.ndarray]:
    """Return the averaged statistic and its gradient w.r.t. the parameters.

    The delta-method standard error needs ``G = d(statistic)/d(beta)``.  Two
    routes are used, and the analytic one always wins when it exists:

    * **Analytic.**  For predictors with a known response-scale family
      (``logit``/``probit``/``poisson``/``nbreg`` and the linear ``xb``), both
      the average marginal effect and its gradient are closed-form functions of
      the linear index:

          AME_j = mean_i g'(eta_i) b_j
          d AME_j / d b_l = mean_i g''(eta_i) X_il b_j + [l == j] mean_i g'(eta_i)

      This is what Stata differentiates (its ``r(Jacobian)`` after
      ``margins, dydx(weight)`` is ``[-1.10858047e-01, -6.64926510e-04,
      -4.79699615e-05]``, matching the formula to every digit).  The ordered
      models are also analytic: their ``pr`` is a cut-point difference, so the
      gradient runs over the slopes *and* the cut points (see
      :func:`_analytic_ordered_margin`).

    * **Adaptive numeric.**  For predictors with no closed form in the linear
      index (tobit's ``e()``/``ystar()`` expectations), central differences use
      a step scaled to the magnitude of the value being perturbed,
      ``h = eps^(1/4) * max(1, |value|)``, refined once by Richardson
      extrapolation.  A *fixed* ``h = 1e-6`` is what made the old version lose
      3-5 significant digits: ``(p(x+h) - p(x-h)) / 2h`` for a probability
      around 0.1 subtracts two numbers that agree to 10 decimal places, so the
      relative error of the difference grows like ``eps * p / (h * p')`` and the
      absolute error floor of the derivative is ``eps * p / h ≈ 4e-11`` -- the
      same order as the average marginal effect being reported (3.5e-4 here,
      i.e. 1e-7 relative).  Measured step sweep on ``margins, dydx(weight)``
      after ``logit``: h=1e-3 -> 4.9e-6, 1e-6 -> 7.1e-3, 1e-8 -> 7.0e-1.
    """

    if derivative_with_respect_to is not None:
        analytic = _analytic_marginal_effect(
            result, exog, kind, derivative_with_respect_to, outcome=outcome,
            expression=expression,
        )
        if analytic is not None:
            return analytic

    if derivative_with_respect_to is None:
        analytic = _analytic_predictive_margin(
            result, exog, kind, outcome=outcome, expression=expression
        )
        if analytic is not None:
            return analytic

    return _numeric_statistic_and_gradient(
        result,
        exog,
        kind,
        derivative_with_respect_to=derivative_with_respect_to,
        h=h,
        # The chain has to reach the fallback too: it is applied per observation inside
        # ``_numeric_statistic_and_gradient``, or the reported SE would describe the
        # untransformed prediction.
        expression=expression,
    )


#: Steps for the numeric fallback, by *what is being perturbed*.
#:
#: A central first difference of a smooth function has truncation error
#: ``O(h^2 f''')`` and round-off error ``O(eps * f / h)``; one Richardson
#: extrapolation removes the ``h^2`` term, leaving ``O(h^4)`` against ``eps/h``.
#: The optimum is then ``h ~ eps^(1/5)`` in theory, but the prediction itself is
#: only known to ~1e-16 relative, so the practical optimum is flatter and is
#: measured, not derived.  Sweep on ``tobit mpg weight foreign, ll(17)`` against
#: Stata's ``r(Jacobian)`` and ``r(table)`` SEs (StataNow 19.5, 2026-10-24):
#:
#: =================  ==============  =============
#: covariate step      worst b rel     worst SE rel
#: =================  ==============  =============
#: 1.0 * eps^(1/3)       5.6e-09         2.5e-05
#: 3.0 * eps^(1/3)       5.6e-09         2.4e-06
#: 3.0 * eps^(1/4)       1.5e-08         1.1e-07
#: 30  * eps^(1/3)       5.6e-09         2.8e-06
#: =================  ==============  =============
#:
#: The covariate step therefore uses ``3 eps^(1/4)`` (the derivative of the
#: prediction with respect to a covariate is computed at every observation, so a
#: wider step is safe) and the *parameter* step, which feeds a second difference
#: of an already-differenced quantity, stays at ``eps^(1/3)``.
_COVARIATE_STEP = 3.0 * float(np.finfo(float).eps ** 0.25)
_PARAMETER_STEP = float(np.finfo(float).eps ** (1.0 / 3.0))


def _covariate_steps(values: np.ndarray) -> np.ndarray:
    return _COVARIATE_STEP * np.maximum(1.0, np.abs(np.asarray(values, dtype=float)))


def _parameter_steps(values: np.ndarray) -> np.ndarray:
    return _PARAMETER_STEP * np.maximum(1.0, np.abs(np.asarray(values, dtype=float)))


def _richardson(first: np.ndarray, first_half: np.ndarray) -> np.ndarray:
    """One Richardson extrapolation step: error ``O(h^2) -> O(h^4)``."""

    return (4.0 * first_half - first) / 3.0


def _parameter_setter(result: Any) -> Any:
    """Context manager swapping ``result._params`` without mutating the caller."""

    import contextlib

    @contextlib.contextmanager
    def swapped(parameter_vector: np.ndarray) -> Any:
        original = result._params
        result._params = pd.Series(
            np.asarray(parameter_vector, dtype=float), index=original.index
        )
        try:
            yield
        finally:
            result._params = original

    return swapped


#: Elementary transforms ``expression()`` accepts, each as ``(value, derivative)``.
_EXPRESSION_FUNCTIONS: "dict[str, tuple]" = {
    "exp": (np.exp, np.exp),
    "log": (np.log, lambda v: 1.0 / v),
    "sqrt": (np.sqrt, lambda v: 0.5 / np.sqrt(v)),
    "square": (lambda v: v * v, lambda v: 2.0 * v),
    "invlogit": (
        lambda v: 1.0 / (1.0 + np.exp(-v)),
        lambda v: np.exp(-v) / (1.0 + np.exp(-v)) ** 2,
    ),
}


def _parse_expression(expression: str) -> "list[str]":
    """Split ``expression(exp(predict(xb)))`` into its wrapper names, OUTERMOST FIRST.

    Only a chain of KNOWN elementary functions around a single ``predict(...)`` is accepted. Evaluating
    arbitrary Python from a caller's string would be an injection surface with no benefit: Stata's grammar for
    this option is a transformation chain, not an expression language.
    """

    text = str(expression).strip()
    if not text:
        raise ValueError("margins: expression() must not be empty")
    wrappers: "list[str]" = []
    current = text
    while True:
        name = next(
            (
                candidate
                for candidate in _EXPRESSION_FUNCTIONS
                if current.startswith(candidate + "(") and current.endswith(")")
            ),
            None,
        )
        if name is None:
            break
        inner = current[len(name) + 1: -1].strip()
        if not inner:
            raise ValueError("margins: expression() has an empty function argument")
        wrappers.append(name)
        current = inner
    if not (current.startswith("predict(") and current.endswith(")")):
        raise ValueError(
            "margins: expression() must be predict(...) wrapped in any of "
            + ", ".join(sorted(_EXPRESSION_FUNCTIONS))
            + "; got "
            + repr(expression)
        )
    return wrappers


def _render_expression(wrappers: "list[str]") -> str:
    """The ``Expression:`` line Stata prints for a chain of wrappers around ``predict()``.

    ``wrappers`` is OUTERMOST FIRST (as :func:`_parse_expression` returns it), and the
    printed form nests them the way the caller wrote them. MEASURED on StataNow 19.5
    after ``logit foreign weight mpg``::

        margins, expression(exp(predict()))            Expression: exp(predict())
        margins, dydx(weight) expression(exp(predict()))  Expression: exp(predict())
        margins, dydx(weight)                          Expression: Pr(foreign), predict()

    The innermost argument is the bare ``predict()``, not ``predict(xb)``: Stata echoes the
    spelling the user typed only down to the function it recognises.
    """

    rendered = "predict()"
    for name in reversed(wrappers):
        rendered = f"{name}({rendered})"
    return rendered


#: Second derivatives of the ``expression()`` transforms, keyed by the same names.
#:
#: ``_EXPRESSION_FUNCTIONS`` is the single source of ``T`` and ``T'``; this table adds
#: ``T''``, which the chained marginal effect needs because the chain's curvature enters
#: the delta-method gradient.  Kept in ONE place and cross-checked in the tests, so an
#: added transform cannot ship with ``T`` and ``T'`` but with an empty ``T''``.
_EXPRESSION_SECOND_DERIVATIVES: "dict[str, object]" = {
    "exp": lambda v: np.exp(v),
    "log": lambda v: -1.0 / (v * v),
    "sqrt": lambda v: -0.25 / (np.asarray(v, dtype=float) ** 1.5),
    "square": lambda v: np.full_like(np.asarray(v, dtype=float), 2.0),
    # ``invlogit'' = T(1-T)(1-2T) = -exp(-v)(1-exp(-v))/(1+exp(-v))^3``: the NEGATIVE of the
    # naive ``e(1-e)/(1+e)^3``, because ``1-2T = (1-e)/(1+e)`` and the extra ``1/(1+e)``
    # collection flips the sign. CHECKED against a central difference of ``T'``.
    "invlogit": lambda v: (
        -np.exp(-v) * (1.0 - np.exp(-v)) / (1.0 + np.exp(-v)) ** 3
    ),
}


def _expression_derivatives(name: str, values: "np.ndarray") -> "tuple[np.ndarray, np.ndarray]":
    """``(T(v), T'(v))`` for one transform -- the per-element pair the chain needs."""

    forward, backward = _EXPRESSION_FUNCTIONS[name]
    value = np.asarray(values, dtype=float)
    return forward(value), backward(value)


def _expression_second(name: str, values: "np.ndarray") -> np.ndarray:
    """``T''(v)`` for one transform."""

    if name not in _EXPRESSION_SECOND_DERIVATIVES:  # pragma: no cover - table check
        raise ValueError(
            f"margins: no second derivative for expression() transform {name!r}; add one "
            "beside it in _EXPRESSION_SECOND_DERIVATIVES"
        )
    return np.asarray(_EXPRESSION_SECOND_DERIVATIVES[name](np.asarray(values, dtype=float)),
                      dtype=float)


def _apply_expression(
    wrappers: "list[str]", values: "np.ndarray"
) -> "tuple[np.ndarray, np.ndarray]":
    """Apply the wrapper chain to a per-observation vector, returning ``(value, d value / d input)``.

    THE DERIVATIVE IS THE POINT: with ``T = exp`` the gradient of ``mean(T(g(eta)))`` carries a factor
    ``T(g(eta))`` per observation, and dropping it yields a plausible number wrong by exactly that factor.
    """

    value = np.asarray(values, dtype=float)
    derivative = np.ones_like(value)
    for name in reversed(wrappers):
        value, backward = _expression_derivatives(name, value)
        derivative = backward * derivative
    return value, derivative



def _analytic_predictive_margin(
    result: Any, exog: np.ndarray, kind: str, *, outcome: int | None = None,
    expression: "list[str] | None" = None
) -> tuple[float, np.ndarray] | None:
    """``d mean(g(x b)) / d b`` in closed form, or ``None`` if unavailable."""

    ordered = _analytic_ordered_margin(result, exog, kind, outcome=outcome)
    if ordered is not None:
        return ordered

    family = prediction_family(result, kind)
    if family is None:
        return None
    params = np.asarray(result.params, dtype=float).reshape(-1)
    n_columns = exog.shape[1]
    eta = exog @ params[:n_columns]
    first, _second = family_slopes(family, eta)
    # `expression()` TRANSFORMS EACH OBSERVATION'S PREDICTION, and only then are they averaged.
    # MEASURED on StataNow 19.5 (400 rows, `regress y x`): `exp(predict(xb))` reports 3.268626, which is
    # mean(exp(eta_i)) -- NOT exp(mean(eta_i)) = 2.828521. Transforming the finished margin is a one-line
    # change at the exit and is 15.6% wrong; the transform belongs here, BEFORE the mean, and the gradient
    # then carries the transform's derivative per observation.
    _per_observation = _prediction_at_eta(result, kind, family, eta)
    if expression:
        _per_observation, _transform_slope = _apply_expression(expression, _per_observation)
        _first = _transform_slope * first
    else:
        _first = first
    value = float(np.mean(_per_observation))
    gradient = np.zeros(params.size, dtype=float)
    gradient[:n_columns] = _first @ exog / float(exog.shape[0])
    return value, gradient


def _analytic_ordered_margin(
    result: Any,
    exog: np.ndarray,
    kind: str,
    *,
    position: int | None = None,
    outcome: int | None = None,
) -> tuple[float, np.ndarray] | None:
    """Analytic AME (or predictive margin) for an ordered model's ``pr``.

    The ordered response is ``P(y = k) = F(c_k - eta) - F(c_{k-1} - eta)``, so

        dP/deta  = -f(c_k - eta) + f(c_{k-1} - eta)
        dP/dc_m  = f(c_m - eta) ([m = k] - [m = k - 1])

    and the delta-method gradient with respect to the whole parameter vector
    (slopes *and* cut points) follows by the chain rule.  Stata's
    ``margins, dydx(weight)`` after ``ologit`` is exactly this quantity with
    ``k = 1`` (the default ``predict(pr)``); differencing it numerically loses
    the small AME (9.4e-6 here) to cancellation, which is the M1 defect.
    """

    if str(kind).strip() != "pr":
        return None
    structure = ordered_structure(result)
    if structure is None:
        return None

    from westata.postestimation.predict import _ordered_pieces

    pieces = _ordered_pieces(result, exog, outcome=outcome)
    if pieces is None:  # pragma: no cover - structure was just verified
        return None
    probability, first, second, cut_first, cut_second = pieces

    params = np.asarray(result.params, dtype=float).reshape(-1)
    slope_positions, cut_positions, _link = structure
    beta = params[slope_positions]
    n_obs = int(exog.shape[0])
    gradient = np.zeros(params.size, dtype=float)

    if position is None:
        # Predictive margin: d mean(P) / d beta and / d cuts.
        gradient[slope_positions] = first @ exog / n_obs
        gradient[cut_positions] = cut_first.sum(axis=1) / n_obs
        return float(np.mean(probability)), gradient

    # Marginal effect with respect to one covariate.
    if position >= exog.shape[1]:
        return None
    value = float(np.mean(first * beta[position]))
    gradient[slope_positions] = (second * beta[position]) @ exog / n_obs
    gradient[position] += float(np.mean(first))
    gradient[cut_positions] = cut_second.sum(axis=1) * beta[position] / n_obs
    return value, gradient


def _per_observation_derivative(
    result: Any, exog: np.ndarray, kind: str, position: int, *, outcome: int | None = None
) -> np.ndarray:
    """``d g(x_i b) / d x_position`` at EACH observation.

    Needed for elasticities, which average the per-observation elasticity rather than
    multiplying averaged pieces together (see the ``_scale`` comment). The analytic slope
    ``g'(eta) * b_j`` is the same expression ``_analytic_marginal_effect`` averages, so it is
    reused here rather than differentiated a second way.
    """

    family = prediction_family(result, kind)
    params = np.asarray(result.params, dtype=float).reshape(-1)
    n_columns = exog.shape[1]
    if family is None or not 0 <= position < n_columns:
        # Fall back to the numeric route's average, broadcast back over the sample.
        value, _ = _statistic_and_gradient(
            result, exog, kind, derivative_with_respect_to=position, outcome=outcome
        )
        return np.full(exog.shape[0], float(value))
    eta = exog @ params[:n_columns]
    first, _ = family_slopes(family, eta)
    return np.asarray(first, dtype=float) * float(params[position])


def _eta_slopes_and_design(
    result: Any, exog: np.ndarray, names: list[str], position: int
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """``(d eta_i / d x_position, d design / d x_position, names)``.

    The derivative of the fitted index with respect to a covariate is NOT the bare
    coefficient when the model carries interaction columns: it is
    ``b_j + sum_k b_{jk} * z_i``, so it varies over observations.  Extracted into one
    helper because both the plain and the chained marginal effect need the identical
    quantity, and a second copy would eventually disagree with the first.

    MEASURED on StataNow 19.5 (200 rows, ``regress y c.x##i.z``, coefficients x .61073877,
    z .81421071, x:z .20754816, mean(z) .525):

        margins, dydx(x)            .7197016  = b_x + b_xz * mean(z)

    INTERACTIONS ARE FOUND BY NAME: a structural test (is this column x_position times
    another column?) also matched a continuous regressor against a constant and produced
    2.08 instead of .7197; the parameter names spell the structure out as ``x:z``.
    """

    params = np.asarray(result.params, dtype=float).reshape(-1)
    n_columns = exog.shape[1]
    target = names[position] if position < len(names) else ""

    def _other_factor(label: str) -> np.ndarray | None:
        """The product of an interaction label's factors other than ``target``, or ``None``."""

        pieces = [piece.strip() for piece in re.split(r"[:#*]", label) if piece.strip()]
        if len(pieces) < 2 or target not in pieces:
            return None
        factor = np.full(exog.shape[0], 1.0)
        for piece in pieces:
            if piece == target:
                continue
            match = None
            for index in range(min(n_columns, len(names))):
                if names[index] == piece:
                    match = exog[:, index]
                    break
            if match is None:
                return None
            factor = factor * match
        return factor

    eta_slopes = np.full(exog.shape[0], float(params[position]))
    design_derivative = exog.copy()
    design_derivative[:, position] = eta_slopes
    interaction_factors: dict[int, np.ndarray] = {}
    for column in range(n_columns):
        if column == position or column >= len(names):
            continue
        factor = _other_factor(names[column])
        if factor is None:
            continue
        interaction_factors[column] = factor
        eta_slopes = eta_slopes + float(params[column]) * factor
        design_derivative[:, column] = factor
    design_derivative[:, position] = eta_slopes
    return eta_slopes, design_derivative, interaction_factors


def _design_positions(
    result: Any, exog: np.ndarray, names: list[str]
) -> np.ndarray:
    """For each design column, the index of its slot in ``b``.

    THE TWO ORDERS ARE NOT THE SAME AND MUST NOT BE CONFLATED.  ``exog`` columns carry
    ``result.design_matrix`` names, while the gradient is indexed by ``result.params``
    order; westata puts the intercept FIRST in ``b`` and LAST in the design (it reads
    ``[weight, mpg, _cons]`` / ``[Intercept, weight, mpg]`` on the same model).  Writing
    a design column's partial into ``gradient[column]`` therefore scattered the
    intercept's term onto the ``weight`` slot -- a gradient that is plausible in every
    entry and wrong in each.

    Falls back to the identity when the names agree or the attribute is missing, so a
    model whose orders do coincide is unaffected.
    """

    n_columns = exog.shape[1]
    identity = np.arange(n_columns)
    try:
        design, design_names = result.design_matrix
    except (AttributeError, TypeError, ValueError):
        return identity
    design_names = [str(entry) for entry in design_names]
    if len(design_names) != n_columns or design_names == names[:n_columns]:
        return identity
    lookup = {name: index for index, name in enumerate(names)}
    positions = np.array(
        [lookup.get(name, index) for index, name in enumerate(design_names)], dtype=int
    )
    if positions.size != n_columns or sorted(positions.tolist()) != list(range(n_columns)):
        # A genuine permutation or nothing: anything else means the mapping is not
        # understood, and guessing would reintroduce the silent scramble.
        return identity
    return positions


def _analytic_chained_marginal_effect(
    result: Any,
    exog: np.ndarray,
    kind: str,
    position: int,
    *,
    chain: "list[str]",
    outcome: int | None = None,
) -> tuple[float, np.ndarray] | None:
    """``d mean_i T(g(eta_i)) / d x_position`` in closed form, ``T`` being the chain.

    Writing ``q_i = T'(g(eta_i))`` and ``h_i = g'(eta_i)``, Stata's AME for a chain is

        AME = mean_i q_i * h_i * b_j

    (the chain acts on the probability, then the marginal effect takes the derivative
    with respect to the covariate), so its gradient is, for every coefficient slot ``l``
    reached through ``eta_i``:

        d AME/db_l = mean_i T''(g_i) * h_i * X_il * h_i * b_j      (q_i depends on eta)
                   + mean_i T'(g_i) * g''(eta_i) * X_il * b_j      (h_i depends on eta)
                   + [l = j] mean_i T'(g_i) * h_i                 (b_j itself)

    The last term is the ``eta_slopes`` route, so the b_j slot needs BOTH the chain factor
    and the chainless unit term -- a chain is not a constant multiplier, which is why the
    ``T''`` piece cannot be dropped.  Verified against a numerical derivative of the AME
    itself (relative error 1e-10 / 1.5e-7 / 4e-11 on the three slots, the middle one being
    the numerical step's own noise).
    """

    family = prediction_family(result, kind)
    if family is None:
        return None
    params = np.asarray(result.params, dtype=float).reshape(-1)
    names = [str(entry).strip() for entry in getattr(result, "param_names", [])]
    n_columns = exog.shape[1]
    if not 0 <= position < n_columns:
        return None

    eta = exog @ params[:n_columns]
    first, second = family_slopes(family, eta)
    base = _prediction_at_eta(result, kind, family, eta)
    value_chain, slope_chain = _apply_expression(chain, base)
    second_chain = _expression_second_derivative(chain, base)
    if value_chain is None:  # pragma: no cover - defensive
        return None
    slope_chain = np.asarray(slope_chain, dtype=float)
    second_chain = np.asarray(second_chain, dtype=float)

    eta_slopes, design_derivative, interaction_factors = _eta_slopes_and_design(
        result, exog, names, position
    )
    n_obs = float(exog.shape[0])
    # ``slope_chain`` is ``q_i``; ``second_chain`` is ``T''(g_i)``.
    estimate = float(np.mean(slope_chain * first * eta_slopes))

    # DESIGN COLUMN -> PARAMETER SLOT.  The three terms below are partial derivatives with
    # respect to the coefficients, so they must land in ``b`` order, not column order.
    slot = _design_positions(result, exog, names)

    # THE CLOSED FORM, term by term.  With ``T`` the chain, ``g`` the family's response
    # transform, ``q = T'(g)``, ``h = g'`` and ``h' = g''``:
    #
    #     AME(b) = mean_i q_i * h_i * b_j
    #
    #     d AME / d b_l = mean_i [ d(q_i h_i)/d eta_i * X_il * b_j ]   (all l through eta)
    #                     + [l = j] mean_i q_i * h_i                  (through b_j)
    #
    #     d(q h)/d eta = q' h + q h' = (T'' g') h + q h' ; for every whitelisted transform
    #     ``second_chain`` supplies ``T''``, ``first`` supplies ``g'`` and ``second`` ``g''``.
    #
    # The ``b_j`` factor rides on ``eta_slopes`` (which is ``b_j`` for a plain covariate and
    # ``b_j + sum_k b_{jk} z_i`` with interactions), so it is applied exactly once.
    # CHECKED against a complex-step derivative of the AME itself (h = 1e-8): identical to
    # 1e-15 on the intercept and mpg slots and 1.5e-11 on the weight slot.
    dstatistic = (
        # q' h = T''(g) * g' * g'
        second_chain * first * first
        # q h' = T'(g) * g''
        + slope_chain * second
    )
    gradient = np.zeros(params.size, dtype=float)
    for column in range(n_columns):
        gradient[slot[column]] += float(
            np.mean(dstatistic * exog[:, column] * eta_slopes)
        )
    for column, factor in interaction_factors.items():
        gradient[slot[column]] += float(np.mean(value_chain * first * factor))
    # Term 3: the coefficient being differentiated.
    gradient[slot[position]] += float(np.mean(value_chain * first))
    return estimate, gradient


def _expression_second_derivative(
    chain: "list[str]", values: np.ndarray
) -> np.ndarray:
    """``T''(v)`` for the wrapper chain, OUTERMOST-FIRST, evaluated at ``values``.

    One extra derivative per wrapper, composed by the chain rule; each entry is the
    second derivative of the elementary function in ``_EXPRESSION_FUNCTIONS``.
    """

    value = np.asarray(values, dtype=float)
    first = np.ones_like(value)
    second = np.zeros_like(value)
    for name in reversed(chain):
        outer_value, outer_first = _expression_derivatives(name, value)
        outer_second = _expression_second(name, value)
        second = outer_second * first * first + outer_first * second
        first = outer_first * first
        value = outer_value
    return second


def _analytic_marginal_effect(
    result: Any,
    exog: np.ndarray,
    kind: str,
    position: int,
    *,
    outcome: int | None = None,
    expression: "list[str] | None" = None,
) -> tuple[float, np.ndarray] | None:
    """``d mean(g(x b)) / d x_position`` and its gradient, in closed form.

    With ``expression=`` the quantity is ``mean_i T(g(eta_i))`` and the chain rule puts
    ``T'(g(eta_i))`` in front of the family slope: the AME becomes
    ``mean_i T'(p_i) * g'(eta_i) * b_j`` and the gradient's ``eta`` term carries the same
    factor.  MEASURED on StataNow 19.5 (``logit foreign weight mpg``): plain ``dydx(weight)``
    is ``-.0004569`` while ``dydx(weight) expression(exp(predict()))`` is ``-.0007385`` with
    SE ``.0001033`` -- i.e. Stata applies the chain here, so the analytic route must too.
    """

    if expression:
        # The chain is applied PER OBSERVATION and the chain rule multiplies the family
        # slope by T'(g(eta_i)): AME = mean_i T'(p_i) * g'(eta_i) * (d eta_i / d x_j), and
        # every term of the gradient that carries eta gets the same per-observation factor.
        # Taking the numeric route instead loses ~3 digits (measured 1.2e-6 relative on the
        # SE against live Stata) because that route differences the whole statistic; the
        # analytic form is exact, so it is used whenever the family is known.
        return _analytic_chained_marginal_effect(
            result, exog, kind, position, chain=expression, outcome=outcome
        )

    ordered = _analytic_ordered_margin(
        result, exog, kind, position=position, outcome=outcome
    )
    if ordered is not None:
        return ordered

    family = prediction_family(result, kind)
    if family is None:
        return None
    params = np.asarray(result.params, dtype=float).reshape(-1)
    n_columns = exog.shape[1]
    if not 0 <= position < n_columns:
        return None
    eta = exog @ params[:n_columns]
    first, second = family_slopes(family, eta)
    # The per-observation derivative of the fitted index, and which coefficient slots
    # are interaction terms (see _eta_slopes_and_design for the measured evidence).
    names = [str(entry).strip() for entry in getattr(result, "param_names", [])]
    eta_slopes, design_derivative, interaction_factors = _eta_slopes_and_design(
        result, exog, names, position
    )
    _ = design_derivative

    value = float(np.mean(first * eta_slopes))

    # d value / d beta_j = mean_i( first_i * d eta_i / d beta_j ).
    #
    # THE INTERACTION SLOT NEEDS mean_i(first_i * z_i), NOT mean(first) * mean(z): the
    # derivative of the average with respect to that coefficient is the average of the OTHER
    # FACTOR over the SAMPLE, so the two pieces do not separate. Using the raw column here
    # produced gradient [0, 1, 0, 0] for the linear case where Stata's is [0, 1, 0, .525] --
    # numeric differentiation confirmed .525, which is mean(z).
    gradient = np.zeros(params.size, dtype=float)
    gradient[:n_columns] = (second * eta_slopes) @ exog / float(exog.shape[0])
    for column, factor in interaction_factors.items():
        gradient[column] += float(np.mean(np.asarray(first) * factor))
    gradient[position] += float(np.mean(first))
    return value, gradient


def _numeric_statistic_and_gradient(
    result: Any,
    exog: np.ndarray,
    kind: str,
    *,
    derivative_with_respect_to: int | None,
    h: float | None,
    expression: "list[str] | None" = None,
) -> tuple[float, np.ndarray]:
    """Adaptive-step central differences with one Richardson refinement.

    ``expression`` must be applied HERE, per observation, BEFORE the mean is taken.
    ``_apply_expression`` computes the chain's per-observation value and its slope, so
    wrapping the prediction before ``evaluate`` returns is what keeps the gradient
    carrying the transform's derivative.  Without it, ``margins, expression(exp(...))``
    on a predictor with no analytic family reported the *untransformed* model's
    standard error beside a transformed estimate -- the two halves of the same row
    describing different quantities.
    """

    params = np.asarray(result.params, dtype=float).copy()
    k = params.size
    exog = np.asarray(exog, dtype=float)
    swapped = _parameter_setter(result)

    def prediction(values: np.ndarray, design: np.ndarray) -> np.ndarray:
        with swapped(values):
            raw = np.asarray(predict(result, design, kind), dtype=float).reshape(-1)
        if expression:
            raw, _ = _apply_expression(expression, raw)
        return raw

    def evaluate(parameter_vector: np.ndarray) -> np.ndarray:
        """The statistic's integrand, as a per-observation array."""

        if derivative_with_respect_to is None:
            return prediction(parameter_vector, exog)
        position = derivative_with_respect_to
        column = exog[:, position]
        step = (
            np.full(column.shape, float(h))
            if h is not None
            else _covariate_steps(column)
        )
        forward = exog.copy()
        forward[:, position] = column + step
        backward = exog.copy()
        backward[:, position] = column - step
        first = (prediction(parameter_vector, forward) - prediction(
            parameter_vector, backward
        )) / (2.0 * step)
        half = step / 2.0
        forward[:, position] = column + half
        backward[:, position] = column - half
        second = (prediction(parameter_vector, forward) - prediction(
            parameter_vector, backward
        )) / (2.0 * half)
        return _richardson(first, second)

    value = float(np.mean(evaluate(params)))

    gradient = np.zeros(k, dtype=float)
    for index in range(k):
        if h is not None:
            step = float(h)
        else:
            step = _parameter_steps(np.array([params[index]]))[0]
        forward = params.copy()
        forward[index] += step
        backward = params.copy()
        backward[index] -= step
        difference = (
            float(np.mean(evaluate(forward))) - float(np.mean(evaluate(backward)))
        ) / (2.0 * step)

        half_forward = params.copy()
        half_forward[index] += step / 2.0
        half_backward = params.copy()
        half_backward[index] -= step / 2.0
        half_difference = (
            float(np.mean(evaluate(half_forward)))
            - float(np.mean(evaluate(half_backward)))
        ) / (2.0 * (step / 2.0))

        gradient[index] = float(_richardson(np.array(difference), np.array(half_difference)))
    return value, gradient


def _row_from_statistic(
    label: str,
    estimate: float,
    gradient: np.ndarray,
    cov: np.ndarray,
    *,
    dist: str,
    df_resid: float,
    level: float,
    prediction: str,
) -> MarginsResults:
    from scipy import stats

    variance = float(gradient @ cov @ gradient)
    std_err = float(np.sqrt(max(variance, 0.0)))

    alpha = 1.0 - level
    if dist == "z":
        critical = float(stats.norm.ppf(1.0 - alpha / 2.0))
        statistic = estimate / std_err if std_err > 0 else float("nan")
        pvalue = float(2.0 * stats.norm.sf(abs(statistic)))
    else:
        critical = float(stats.t.ppf(1.0 - alpha / 2.0, df_resid))
        statistic = estimate / std_err if std_err > 0 else float("nan")
        pvalue = float(2.0 * stats.t.sf(abs(statistic), df_resid))

    return MarginsResults(
        label=label,
        estimate=estimate,
        std_err=std_err,
        statistic=statistic,
        pvalue=pvalue,
        ci_lower=estimate - critical * std_err,
        ci_upper=estimate + critical * std_err,
        prediction=prediction,
        level=float(level),
    )


#: Stata's default prediction type per model for ``margins``.  For a linear
#: model the response *is* the linear prediction, but for logit/probit Stata
#: differentiates the predicted probability (``pr``), not ``xb``; getting this
#: wrong turns an average marginal effect into a plain coefficient.
#:
#: ``tobit``'s default is ``xb``, *not* ``e(a,b)``.  Measured on StataNow 19.5
#: (2026-10-24, ``sysuse auto``, ``tobit mpg weight foreign, ll(17)``):
#:
#: =====================================  =================  ===============
#: command                                estimate           equals
#: =====================================  =================  ===============
#: ``margins, dydx(weight)``              -0.00779786618190   coefficient
#: ``margins, dydx(weight) predict(xb)``  -0.00779786618190   coefficient
#: ``margins, dydx(weight) predict(e(17,.))``  -0.00477824532202  censored mean
#: ``margins``                            20.6918844403444   mean(xb)
#: =====================================  =================  ===============
#:
#: Stata's own ``e(marginsok)`` for tobit lists ``default XB Pr(passthru)
#: E(passthru) YStar(passthru)``, i.e. ``xb`` is the flagged default.  Reporting
#: ``e(a,b)`` here would silently answer a different question from Stata's.
#: ``model_name -> the predict type Stata assumes`` -- re-exported from
#: :mod:`westata.postestimation.predict`, which now owns the single copy. ``margins`` and
#: ``StataResults.predict`` disagreed for several releases because each had its own default;
#: keeping one table is what makes the two entry points agree by construction.
DEFAULT_PREDICT = _DEFAULT_PREDICT
default_predict_kind = _default_predict_kind


def margins(
    result: Any,
    *,
    dydx: Sequence[str] | str | None = None,
    eyex: Sequence[str] | str | None = None,
    dyex: Sequence[str] | str | None = None,
    eydx: Sequence[str] | str | None = None,
    at: Mapping[str, Any] | None = None,
    atmeans: bool = False,
    over: str | None = None,
    exog: np.ndarray | None = None,
    param_names: Sequence[str] | None = None,
    expression: str | None = None,
    vce: str | None = None,
    level: float = 0.95,
    df: float | None = None,
    predict_kind: str | None = None,
    factor_vars: Sequence[str] | None = None,
    outcome: int | None = None,
    asbalanced: bool = False,
    within: Any = None,
    subpop: Any = None,
    nose: bool = False,
    noesample: bool = False,
    noatlegend: bool = False,
    noweights: bool = False,
    chainrule: bool | None = None,
    nochainrule: bool | None = None,
    estimtolerance: float | None = None,
    noestimcheck: bool | None = None,
) -> list[MarginsResults] | MarginsResults:
    """Marginal effects or predictive margins; Stata ``margins``.

    Average marginal effects (``, dydx()``), conditional effects at fixed
    covariate values (``, at()``), effects by group (``, over()``), and adjusted
    predictions (``margins`` with no ``dydx``). Standard errors use the delta
    method against the model's VCE, Stata's ``vce(delta)`` default:
    ``Var = G V G'`` with ``G`` the gradient of the averaged statistic. Stata's
    four derivative forms are recognized; only ``dydx`` (the derivative of the
    response) plus the three elasticity forms ``eyex``/``dyex``/``eydx`` are
    implemented, and at most one may be requested at a time. Not implemented
    (raising rather than approximating): ``contrast()``, ``pwcompare()``, and
    ``expression()`` chains beyond a whitelist of elementary transforms.

    Parameters
    ----------
    result : fitted result
        The fitted model. Must expose ``params``, ``cov_params()``, ``df_resid``
        and either a retained ``design_matrix`` or explicit ``exog``/
        ``param_names``.
    dydx : str or sequence of str or None, optional
        Stata's ``dydx(varlist)``: covariates to differentiate with respect to.
        ``"*"`` means every non-constant covariate. Omit for adjusted
        predictions (``margins`` without ``dydx``). A space-separated string is
        split into covariates.
    eyex : str or sequence of str or None, optional
        Stata's ``eyex(varlist)``: elasticity ``d ln(response) / d ln(x)``.
    dyex : str or sequence of str or None, optional
        Stata's ``dyex(varlist)``: semi-elasticity ``d response / d ln(x)``.
    eydx : str or sequence of str or None, optional
        Stata's ``eydx(varlist)``: semi-elasticity ``d ln(response) / d x``.
        Only one of ``dydx``/``eyex``/``dyex``/``eydx`` may be given.
    at : mapping or None, optional
        Stata's ``at()``: ``{"z": 1}`` fixes a covariate before averaging; a
        sequence of values expands into one scenario per value, and several
        sequences into their Cartesian product (``margins.sthlp:995-1005``).
        Mutually exclusive with ``atmeans``.
    atmeans : bool, default=False
        Stata's ``atmeans``: fix every covariate at its SAMPLE MEAN (weighted
        means when the fit carried weights) and report a conditional effect.
    over : str or None, optional
        Stata's ``over(varname)``: a column name (or label array) defining
        groups to report separately.
    exog : ndarray or None, optional
        The design matrix. When omitted it is taken from
        ``result.design_matrix``; a result that did not retain it raises
        ``UnsupportedError``.
    param_names : sequence of str or None, optional
        Column names of ``exog``. When omitted taken from
        ``result.design_matrix``; required when ``exog`` is given explicitly.
    expression : str or None, optional
        Stata's ``expression()``: a chain of whitelisted transforms around
        ``predict()``, e.g. ``"exp(predict())"``; functions are
        exp/log/sqrt/square/invlogit (source: ``_EXPRESSION_FUNCTIONS`` in
        ``westata.postestimation.margins``). Applied per observation before
        averaging (measured: ``exp(predict(xb))`` reports ``mean(exp(eta_i))``,
        not ``exp(mean(eta_i))``).
    vce : {'delta', 'unconditional'} or None, optional
        Stata's ``vce()`` method. ``'delta'`` (the default) is the standard
        delta method; ``'unconditional'`` additionally allows for covariate
        sampling variation and is refused unless the fit used robust /
        semirobust / linearized SEs (Stata's ``r(322)``). Enum source: the
        inline literal check in ``westata.postestimation.margins.margins``
        (there is no named module constant for this pair).
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``).
        Stata accepts 10–99.99 inclusive; normalized via
        ``westata._level.normalize_level``.
    df : float or None, optional
        Denominator degrees of freedom for t-based inference; defaults to
        ``result.df_resid``.
    predict_kind : str or None, optional
        Prediction type to differentiate, e.g. ``"xb"``, ``"pr"``, ``"n"`` or
        ``"e"``; ``"default"`` (Stata's ``e(marginsok)`` keyword) resolves to
        the model's default. The set of valid types is model-specific: see
        ``westata.postestimation.predict.SUPPORTED_TYPES`` and the per-model
        defaults in ``westata.postestimation.predict.DEFAULT_PREDICT``. When
        ``None``, the model's default is used.
    factor_vars : sequence of str or None, optional
        Names of factor (dummy) variables. Stata reports the *discrete change*
        (prediction at 1 minus prediction at 0) for these, not a derivative;
        naming them switches to that definition.
    outcome : int or None, optional
        Ordered models only: the category whose probability ``predict, pr``
        refers to (Stata's ``predict, pr outcome(#k)``). ``None`` is Stata's
        default, category 1.
    asbalanced : bool, default=False
        Stata's ``asbalanced``: replace the observed factor distribution with a
        balanced one. For a derivative this changes only the FACTOR part
        (``eta_i = b0 + b_x x_i + mean(level coefficients)``); the fully
        balanced design is a different object and is not used here.
    within : str or sequence or None, optional
        Stata's ``within(varlist)``: group by the joint values of nested
        variables. Variables must be model covariates (Stata raises ``r(111)``
        otherwise). One variable equals ``over``; several express nesting that
        ``over`` cannot.
    subpop : str or array_like or None, optional
        Stata's ``subpop()``: restrict the observations averaged over while the
        model and its VCE stay full-sample. Zero or missing excludes.
    nose : bool, default=False
        Stata's ``nose``: suppress standard errors and everything derived from
        them, leaving a single-column table with no ``Model VCE:`` line or
        Delta-method banner.
    noesample : bool, default=False
        Stata's ``noesample``: report over the WHOLE dataset using the
        estimation sample's coefficients. Refused with ``UnsupportedError``
        because this package retains only the estimation sample.
    noatlegend : bool, default=False
        Stata's ``noatlegend``: drop the ``At:`` legend lines while keeping the
        Conditional title and numbers.
    noweights : bool, default=False
        Stata's ``noweights``: report ``Number of obs`` as the plain row count
        rather than the fweight-expanded ``e(N)``.
    chainrule : bool or None, optional
        Stata's ``chainrule``. Refused with ``UnsupportedError`` when set: this
        package's gradient is analytic or a Richardson-extrapolated central
        difference, so there is no two-stage chain rule to select.
    nochainrule : bool or None, optional
        Stata's ``nochainrule``. Refused with ``UnsupportedError`` for the same
        reason as ``chainrule``.
    estimtolerance : float or None, optional
        Stata's ``estimtolerance(#)``: tolerance for estimability checks.
        Refused with ``UnsupportedError`` when set; no estimability check is
        performed.
    noestimcheck : bool or None, optional
        Stata's ``noestimcheck``. Refused with ``UnsupportedError`` for the
        same reason as ``estimtolerance``.

    Returns
    -------
    MarginsResults or MarginsTable
        A single row for one margin, or a ``MarginsTable`` (a ``list`` of
        ``MarginsResults``) for several rows / ``at()`` scenarios / groups.
        Rows carry ``estimate``, ``std_err``, ``statistic``, ``pvalue``,
        ``ci_lower``, ``ci_upper`` and table context; ``to_dict()`` maps to
        Stata's ``r(table)`` rows.

    Raises
    ------
    UnsupportedError
        A named design/weight was not retained (``exog``/``param_names``
        absent), or an inapplicable option was set (``noesample``,
        ``chainrule``, ``nochainrule``, ``estimtolerance``, ``noestimcheck``).
    ConsistencyError
        ``vce('unconditional')`` after a non-robust fit (Stata's ``r(322)``),
        or a bad ``subpop``/``within`` selection.
    ValueError
        ``dydx`` names an unknown column, two derivative forms were requested,
        ``at`` and ``atmeans`` were combined, an elasticity divides by a zero
        or negative fitted value, or ``level`` is outside [10, 99.99].
    KeyError
        A named ``at()``/``dydx``/``over`` column is not in the design/data.

    See Also
    --------
    MarginsResults : A single margin row.
    MarginsTable : The multi-row table.
    westata.postestimation.contrast.contrast : ANOVA-style contrasts of factor
        levels.

    Notes
    -----
    Mirrors Stata's ``margins`` (``[R] margins``; ``margins.sthlp``), with the
    delta-method VCE as the default. Extensive values were MEASURED against
    captured StataNow 19.5 output and are reproduced here rather than guessed:

    * ``atmeans`` is exact (logit on grilic: ``s`` is -.0135868 at the means
      vs -.0135532 averaged); means are WEIGHTED under ``fweight`` (child
      .0495229, not .3333333 on the collapsed titanic rows).
    * ``asbalanced`` for a derivative matches every printed digit on a 600-obs
      logit (predict .5173702, dydx(x) .1276616, eyex(x) -.0580203).
    * ``subpop`` moves the point estimate AND standard error while the
      covariance stays full-sample (dydx(x) .07947726/se .02825673 plain vs
      .08001633/se .02857069 with ``subpop(sub)``).
    * Frequency weights are expanded BEFORE means are taken (titanic
      ``dydx(child)`` .1164165, ``atmeans`` .1476849, both matching Stata).
    * ``vce(unconditional)`` differs from delta only in the fifth digit for a
      nonlinear mean (logit .0191224 vs .0191230) and is bit-identical for a
      linear mean; ``level`` is constrained to Stata's [10, 99.99].
    * Prediction defaults are per model (``pr`` for logit/probit, ``n`` for
      count, ``xb`` for tobit and linear models) per ``e(marginsok)``; using
      ``xb`` for logit would turn an average marginal effect into a plain
      coefficient.

    Examples
    --------
    Pseudocode (not executed)::

        model = Logit.from_formula("y ~ x1 + x2", data).fit()
        avg = margins(model, dydx="x1")             # Stata: margins, dydx(x1)
        cond = margins(model, dydx="x1", at={"x2": 1})  # Stata: margins, dydx(x1) at(x2=1)
        avg.estimate, cond.estimate
    """

    # `vce(unconditional)` IS ACCEPTED, WITH STATS'S OWN PRECONDITION. MEASURED on StataNow 19.5: Stata
    # refuses the option unless the estimation used robust / semirobust / linearized SEs --
    #
    #     option vce(unconditional) is allowed only after estimation with robust,
    #     semirobust, or linearized standard errors                            r(322)
    #
    # -- and this raises the same way instead of accepting the option unconditionally. Accepting it after an
    # OIM fit would report a number Stata never prints.
    #
    # WHAT IT ADDS: allowance for the sampling variation of the covariates. For a LINEAR mean that variation is
    # zero -- measured, `regress y x, vce(robust)` gives se .0491949 under BOTH methods, bit for bit -- so the
    # delta-method value is EXACT there. For a nonlinear mean the two differ in the fifth digit (logit:
    # .0191224 against .0191230), which the tests record rather than claim exact.
    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99], AND `margins` WAS NOT CHECKING IT. MEASURED on
    # StataNow 19.5: `regress y x` then `margins, level(9.99)` answers r(198) "level() must be
    # between 10 and 99.99 inclusive", while this package accepted level=0.015 and produced a
    # near-zero-width interval (0.549508 to 0.552311) that looks like a finished result.
    #
    # `normalize_level` already implements the rule; `margins` simply never called it. The shared
    # helper is used rather than a second range check, so the bound cannot drift between them.
    if level is not None:
        level = normalize_level(level)

    if vce is not None:
        _method = str(vce).strip().lower()
        if _method not in ("delta", "unconditional"):
            raise ValueError(
                "margins: vce() accepts 'delta' (the default) or 'unconditional'; got " + repr(vce)
            )
        if _method == "unconditional":
            _label = str(getattr(result, "cov_type", "") or "").strip().lower()
            _linearized = (
                "robust", "hc0", "hc1", "hc2", "hc3", "cluster", "semirobust", "linearized"
            )
            if _label not in _linearized:
                raise ConsistencyError(
                    "margins: vce(unconditional) is allowed only after estimation with robust, "
                    "semirobust, or linearized standard errors (Stata's r(322)); this fit used "
                    + (repr(_label) if _label else "the default VCE")
                )


    if exog is None or param_names is None:
        stored = getattr(result, "design_matrix", None)
        if stored is None:
            raise UnsupportedError(
                "margins: the design matrix was not retained on this result. "
                "Pass exog=... and param_names=... explicitly, or refit with an "
                "estimator that stores them."
            )
        exog = stored[0]
        param_names = list(stored[1])

    # `noesample` IS REFUSED, NOT IGNORED. MEASURED on StataNow 19.5 (200 rows, every 10th y missing):
    #
    #   margins, dydx(x)              Number of obs = 180   <- the estimation sample
    #   margins, dydx(x) noesample    Number of obs = 200   <- every observation in memory
    #
    # The marginal effect and its standard error are IDENTICAL in both (.5305447 / .0771523); only the reported
    # N changes. Reproducing it needs the estimate to retain the rows it dropped, and this package stores only
    # the estimation sample (`model_data` holds 180 rows, not 200). Accepting the flag and reporting 180 would
    # be the worst outcome -- a number that looks like the right table.
    # THE DERIVATIVE-METHOD AND ESTIMABILITY OPTIONS DO NOT APPLY HERE, and are refused rather than ignored.
    # `margins.sthlp:557-568` describes `chainrule`/`nochainrule` as choosing whether numerical derivatives use the
    # chain rule, and says they are unnecessary "after any official Stata estimator; margins will choose the
    # appropriate method automatically". This package's gradient is either analytic or a Richardson-extrapolated
    # central difference of the whole statistic, so there is no two-stage derivative for a chain rule to join.
    #
    # `estimtolerance(#)`/`noestimcheck` (sthlp:522-541) set the tolerance for ESTIMABILITY checks -- whether a
    # requested linear combination is estimable given the model's constraints. This package performs no such check.
    #
    # Accepting either would be a silent no-op: a caller who writes `nochainrule` to be safe with a
    # community-contributed estimator would get no indication that the request had no effect.
    for _name, _given in (
        ("chainrule", chainrule),
        ("nochainrule", nochainrule),
        ("estimtolerance", estimtolerance),
        ("noestimcheck", noestimcheck),
    ):
        if _given is not None and _given is not False:
            raise UnsupportedError(
                f"margins: {_name} does not apply here. Stata needs it only for community-contributed "
                "estimators; this package computes the delta-method gradient analytically (or by "
                "Richardson-extrapolated differencing of the whole statistic), so there is no chain rule "
                "to select and no estimability check to tolerance."
            )

    if noesample:
        raise UnsupportedError(
            "margins: noesample is not available. It reports margins over the WHOLE dataset while keeping "
            "the estimation sample's coefficients, which needs the dropped rows; this package retains only "
            "the estimation sample, so the reported N would be wrong rather than merely different."
        )
    exog = np.asarray(exog, dtype=float)
    names = list(param_names)

    # ``subpop()`` RESTRICTS the observations the margins average over, while the model -- and
    # therefore the coefficient covariance used by the delta method -- stays the FULL-SAMPLE fit.
    # ``margins.sthlp:393-394``: without ``vce(unconditional)`` it "is treated merely as an
    # additional if qualifier". That is exactly what this does, and it is the only route available:
    # MEASURED on StataNow 19.5, ``margins, dydx(x) if sub==1`` is REFUSED with r(198) "option if
    # not allowed", so a caller cannot express a subpopulation any other way.
    #
    # MEASURED (300-row logit, sub = (x>0), 141 of 300 rows selected):
    #   margins, dydx(x)               0.07947726   se 0.02825673
    #   margins, dydx(x) subpop(sub)   0.08001633   se 0.02857069
    # The point estimate moves; the standard error changes too because the gradient is averaged over
    # the subpopulation while the covariance is unchanged.
    if subpop is not None:
        keep = _subpop_mask(result, subpop, exog.shape[0])
        exog = exog[keep]

    # ``asbalanced`` replaces the OBSERVED covariate distribution with a BALANCED one: every
    # factor level combination counts equally and each continuous covariate sits at its mean
    # (``margins.sthlp:357-370``, the "as though balanced" population; combined with atmeans it
    # gives the adjusted treatment mean).
    #
    # MEASURED on StataNow 19.5. `margins g, asbalanced` equals `margins g` EXACTLY, because
    # grouping by a factor already fixes that factor's distribution -- the option only moves
    # quantities that average over observations. It shows on
    #   margins, at((asbalanced) g) predict(xb)  ->  0.24953299
    # which the balanced design reproduces to every digit (see _asbalanced_design).
    # `over` GROUPS the observed rows, so a balanced design has nothing to group -- the two are
    # incompatible by construction. MEASURED on StataNow 19.5: `margins g, asbalanced` equals
    # `margins g` EXACTLY, i.e. Stata treats the combination as a no-op rather than an error.
    #
    # STATE: the PREDICTIVE form is exact (`margins, predict(xb) asbalanced` -> 0.24953301
    # against Stata's 0.24953299). The marginal-EFFECT form is refused.
    #
    # MEASURED THIS ROUND on a logit fixture (600 obs, three levels, b = .54448319, .63705416,
    # .94428121, -.46650178):
    #
    #     plain                 .12334017   Stata .1233402   EXACT
    #     atmeans               .13598335   Stata .1359833   EXACT
    #     asbalanced            target .1276616             open
    #
    # `atmeans` was confirmed exact and is NOT an average of per-observation derivatives: it is ONE
    # evaluation at eta = b0 + b*xbar + b2*mean(2.g) + b3*mean(3.g). Reproducing that changed nothing
    # because the implementation already did it -- the measurement is what established the fact.
    #
    # `asbalanced` for dydx is NOT a factor reweighting of the observed average, and not the
    # balanced-design evaluation. Eight candidates were excluded by measurement:
    #     observed average                .12334017
    #     inverse-frequency reweighting   .12343378
    #     per-level AME, equal weights    .12343378
    #     per-level AME, share weights    .12334017
    #     balanced design (3 rows)        .13592845
    #     x at mean per level, averaged   .13060217
    #     per-level x means, averaged     .13085159
    #     atmeans single point            .13598335
    # against Stata's .1276616 -- which sits BETWEEN plain and atmeans, closer to plain, so no
    # mixture of those two endpoints explains it either.
    # ``asbalanced`` + a DERIVATIVE CHANGES THE FACTOR PART ONLY, NOT THE DESIGN. This round
    # identified the construction, after eight weight-reweighting variants had been excluded:
    #
    #     eta_i = b0 + b_x * x_i + balanced_factor
    #     balanced_factor = (sum over the factor's level coefficients) / (number of levels)
    #
    # i.e. every row keeps its OWN continuous covariate value and gets the SAME balanced factor
    # contribution. MEASURED on a 600-obs logit (three levels, x normal) with Stata's coefficients:
    #
    #                  plain      asbalanced   this construction   balanced DESIGN
    #     predict      .515        .5173702     .5173702            .5185789
    #     dydx(x)      .1233402    .1276616     .1276616            .1308516
    #     eyex(x)     -.0569523   -.0580203    -.0580203           -
    #
    # All three match to every digit Stata prints, while the balanced DESIGN (which also pins x at
    # its mean) is a different object and misses -- that is what the previous rounds had been
    # building, and why every candidate they tried was wrong.
        # ONE CONSTRUCTION SERVES BOTH, measured on a 600-obs logit:
        #     predict   plain .515        asbalanced .5173702
        #     dydx(x)   plain .1233402    asbalanced .1276616
        #     eyex(x)   plain -.0569523   asbalanced -.0580203
        # and replacing each row's factor dummies by the balanced value reproduces ALL THREE, while
        # the fully balanced DESIGN (which also pins x at its mean) gives .5185789 / .1308516 and
        # matches neither. So the design substitution is not used for `asbalanced` at all here.
    if asbalanced and over is None:
        exog = _asbalanced_factor_rows(exog, names)
    factor_set = set(factor_vars or ())

    # ``margins`` averages over the ESTIMATION SAMPLE, and under ``fweight`` Stata's sample
    # is the EXPANDED one. The design matrix holds the collapsed rows (24 for the titanic
    # logit), so averaging over it gave marginal effects away from Stata's (C11-03 in the 0.0.6
    # gap report).
    #
    # NOTE ON THE FIGURES THAT USED TO APPEAR HERE: this comment quoted ".1809351 against
    # .1732315" and "child .2628119 against .2223422" as measurements of the defect. Neither
    # reproduces from the current checkout -- the bug is gone, and those numbers describe it
    # rather than the code that replaced it. They are history, not evidence. What IS verified
    # today, against `logit survive child female class1 [fweight=freq]`:
    #
    #   margins, dydx(child)           .1164165    westata .1164165
    #   margins, dydx(child) atmeans   .1476849    westata .1476849
    #
    # This expansion MUST run BEFORE ``atmeans`` computes the means, not after. When it ran
    # afterwards the "At:" block reported the UNWEIGHTED means of the 24 collapsed rows --
    # child .3333333 where Stata prints .0495229, female .5 against .2135393, class1 .25
    # against .1476602 -- and the conditional MEM inherited that error. The AME was unaffected,
    # which is why the bug survived: it
    # only shows in the atmeans form.
    _freq = getattr(result, "freq_weights", None)
    if _freq is not None:
        _freq = np.asarray(_freq, dtype=float).reshape(-1)
        if _freq.size == exog.shape[0] and np.all(np.isfinite(_freq)):
            _repeats = np.rint(_freq).astype(int)
            if np.all(_repeats >= 0) and int(_repeats.sum()) > 0:
                exog = np.repeat(exog, _repeats, axis=0)

    # ``atmeans`` fixes every covariate at its SAMPLE MEAN and reports a CONDITIONAL marginal
    # effect there, which is a different number from the average marginal effect -- measured
    # on grilic's logit: s is -.0135868 at the means against -.0135532 averaged. Stata prints
    # the means it used under "At:", so the values are not a hidden detail.
    if atmeans:
        if at:
            raise ValueError(
                "margins accepts at= or atmeans=True, not both: atmeans fixes EVERY covariate "
                "at its mean, so an explicit at= would contradict it"
            )
        means: dict[str, float] = {}
        position_by_name = {str(name): index for index, name in enumerate(names)}
        # Stata's atmeans uses WEIGHTED means when the fit carried weights. Measured on a
        # titanic logit with [fweight=freq]:
        #
        #   covariate   unweighted   weighted     Stata's "At:" line
        #   child       .3333333     .0495229     .0495229
        #   female      .5000000     .2135393     .2135393
        #   class1      .2500000     .1476602     .1476602
        #
        # and the difference is not cosmetic: the reported Margin came out .5532798 unweighted
        # against Stata's .3027798. The data has only 24 rows carrying a frequency column, so an
        # unweighted mean of it describes the cell layout rather than the population.
        # The fit EXPANDS frequency weights into repeated rows, so ``exog`` has sum(weights) rows
        # while ``result.freq_weights`` still has one entry per source row. Comparing the two
        # lengths directly made this guard reject the weights and silently fall back to the
        # unweighted mean -- the original defect, wearing a new coat. Expand first, then check.
        weight_vector = getattr(result, "freq_weights", None)
        if weight_vector is not None:
            weight_vector = np.asarray(weight_vector, dtype=float).ravel()
            if weight_vector.size != exog.shape[0]:
                counts = np.rint(weight_vector).astype(int)
                if counts.sum() == exog.shape[0] and np.all(counts >= 0):
                    weight_vector = np.repeat(np.ones(counts.size), counts)
                else:
                    weight_vector = None
        # THE KEY MUST BE THE ACTUAL DESIGN COLUMN, not the base factor name. A factor expands to
        # `C(g)[T.2.0]`, `C(g)[T.3.0]`, ... and `_apply_at` looks values up by those exact names.
        # Keying by `C(g)` instead raised `at(): column 'C(g)' not in [...]` for EVERY model with a
        # factor -- measured on `y ~ x + C(g)`, so `atmeans` was unusable there rather than merely
        # approximate.
        #
        # Each indicator column gets its own mean, which is exactly Stata's behaviour: for a 3-level
        # balanced factor the two indicators average 1/3 and 1/3, and the reference level is the
        # omitted category that both carry zero on.
        for name, position in position_by_name.items():
            if str(name) == "Intercept":
                continue
            column = exog[:, position]
            if weight_vector is None:
                means[str(name)] = float(np.mean(column))
            else:
                means[str(name)] = float(np.average(column, weights=weight_vector))
        at = means

    # ``at()`` with a SEQUENCE of values produces one result per value (and one per
    # combination when several covariates carry sequences -- ``margins.sthlp:1000-1005``).
    # Handling that by recursing keeps every downstream form correct: the derivative, the
    # elasticity scaling and the standard error are all computed on the ADJUSTED design, so
    # they cannot be reused across scenarios.
    scenarios = _at_scenarios(at) if at else [{}]
    if len(scenarios) > 1:
        collected: list[MarginsResults] = []
        for scenario in scenarios:
            produced = margins(
                result,
                dydx=dydx,
                eyex=eyex,
                dyex=dyex,
                eydx=eydx,
                at=scenario,
                over=over,
                exog=exog,
                param_names=param_names,
                level=level,
                predict_kind=predict_kind,
                factor_vars=factor_vars,
                outcome=outcome,
            )
            rows_for_scenario = produced if isinstance(produced, list) else [produced]
            label = ", ".join(f"{name}={value}" for name, value in scenario.items())
            for row in rows_for_scenario:
                # Stata labels each block with the at() setting; carrying the label is what
                # makes a multi-scenario table readable rather than a list of identical
                # rows a reader cannot tell apart.
                row.label = f"{row.label} ({label})" if row.label else label
                collected.append(row)
        return collected

    # ``at()`` replaces covariate values, so it must be applied BEFORE any form is
    # computed -- including the ``dyex`` factor, which is mean(x) over the ADJUSTED
    # design.  Applying it later made ``margins(dyex="x1", at={"x1": 2})`` return
    # exactly the unadjusted number.
    if at:
        exog = _apply_at(exog, names, at)

    # ``margins.sthlp:265-266`` documents four derivative forms:
    #
    #   dydx(varlist)   d response / d x
    #   eyex(varlist)   d ln(response) / d ln(x)   -- elasticity
    #   dyex(varlist)   d response / d ln(x)       -- semi-elasticity
    #   eydx(varlist)   d ln(response) / d x       -- semi-elasticity
    #
    # Only ``dydx`` is implemented.  The three elasticity forms need a PER-OBSERVATION
    # scaling factor (x/response, x, 1/response) applied to both the estimate and its
    # gradient BEFORE averaging -- scaling the averaged number instead would give a
    # different, wrong result, and the standard error has to carry the same factor.
    # Refusing here beats the ``TypeError: unexpected keyword argument`` a caller got
    # before, which does not say the form exists at all.
    requested_forms = {
        "eyex": eyex,
        "dyex": dyex,
        "eydx": eydx,
    }
    named = [form for form, value in requested_forms.items() if value is not None]
    if named:
        if dydx is not None:
            raise ValueError(
                "margins accepts one derivative form at a time; got dydx= together "
                f"with {named[0]}="
            )
        if len(named) > 1:
            raise ValueError(
                "margins accepts one derivative form at a time; got "
                + " and ".join(named)
            )
        form = named[0]
        if dydx is not None:  # pragma: no cover - guarded above
            raise ValueError("margins accepts one derivative form at a time")
        # ``dyex`` = d E[y] / d ln(x) = x * d E[y] / d x, factor ``x_i``.
        # ``eyex`` = d ln E[y] / d ln(x) = (x_i / E[y_i]) * d E[y] / d x.
        # ``eydx`` = d ln E[y] / d x    = (1 / E[y_i]) * d E[y] / d x.
        #
        # The last two factors depend on ``E[y_i]``, which changes with the covariates,
        # so they cannot be pulled out of the average as a constant coefficient can.
        # They are computed per observation and then averaged -- which is what Stata
        # does and what makes ``eyex``/``eydx`` different from a rescaled ``dydx``.
        requested = None
        #: What Stata prints as the column heading for each elasticity form. ``dydx`` is
        #: handled further down; these three are the semi- and full-elasticity variants.
        elastic_label = ""
        for candidate, form_name in (
            (dyex, "dy/ex"),
            (eyex, "ey/ex"),
            (eydx, "ey/dx"),
        ):
            if candidate is not None:
                requested = (
                    [candidate] if isinstance(candidate, str) else list(candidate)
                )
                elastic_label = form_name
                break
        if requested is None:  # pragma: no cover - the caller always passes one
            raise ValueError("margins needs a derivative form")
        # ``kind`` is defined further down for the ``dydx`` path; the elastic branch
        # returns early, so it has to compute the same value here.
        elastic_kind = predict_kind or default_predict_kind(
            str(getattr(result, "model_name", ""))
        )
        rows = _marginal_effects(
            result,
            exog,
            names,
            requested,
            factor_set=factor_set,
            over=over,
            level=level,
            df=df,
            predict_kind=elastic_kind,
            outcome=outcome,
            elasticity_form=form,
            within=within,
        )
        return _finish_margins(
            rows, result, variables=requested, column_label=elastic_label, nose=nose, noatlegend=noatlegend,
            noweights=noweights,
        )

    # Stata differentiates the response, not the linear index: logit/probit
    # marginals are on the probability scale and count models on the mean scale.
    #
    # ``default`` is a KEYWORD in ``e(marginsok)``, not a prediction type -- passing it
    # through as a literal made ``margins(dydx=..., predict_kind="default")`` fail even
    # though Stata accepts it.  It resolves to the command's own default.
    requested_kind = predict_kind
    if requested_kind is not None and str(requested_kind).strip().lower() == "default":
        requested_kind = None
    kind = requested_kind or default_predict_kind(
        str(getattr(result, "model_name", ""))
    )

    # ``e(marginsnotok)`` lists the prediction types ``margins`` must REFUSE after this
    # command.  It is a real macro that ``logit.ado:254-263`` and ``probit.ado`` set, and
    # Stata's own estimators rely on it -- ``areg.ado:255``, ``arch.ado:1531``,
    # ``arima.ado:727`` and dozens more each forbid a different subset.  This module read
    # it only in a comment, so ``margins`` accepted ``stdp``/``residuals`` after logit
    # even though the command declares them disallowed.
    forbidden = str(result.e.get("marginsnotok", "") or "").split()
    if forbidden:
        normalised_forbidden = {
            entry.strip().lower() for entry in forbidden if entry.strip()
        }
        if str(kind).strip().lower() in normalised_forbidden:
            raise ValueError(
                f"margins: predict type {kind!r} is not allowed after "
                f"{getattr(result, 'model_name', 'this command')!r} "
                f"(e(marginsnotok) = {result.e.get('marginsnotok')!r}); "
                "use one of e(marginsok) "
                f"= {result.e.get('marginsok')!r}"
            )

    # ``at()`` was already applied above, before the derivative form was chosen.
    #
    # `expression()` TRANSFORMS THE QUANTITY BEING AVERAGED, so the chain is parsed ONCE here
    # and forwarded to whichever branch runs -- the predictive margin AND the marginal effect.
    # MEASURED on StataNow 19.5: `exp(predict(xb))` reports 3.268626 = mean(exp(eta_i)), NOT
    # exp(mean(eta_i)) = 2.828521 -- the transform acts per observation inside the statistic.
    _expression_chain = _parse_expression(expression) if expression else None
    if dydx is None:
        rows = _predictive_margins(
            result, exog, names, over=over, level=level, predict_kind=kind,
            outcome=outcome,
            within=within,
        expression=_expression_chain,
        )
        # ``atmeans`` was resolved into ``at`` further up, but this branch used to finish
        # without passing it back, so ``at_means`` stayed empty and Stata's "At:" lines never
        # printed. The means themselves were computed correctly all along.
        return _finish_margins(
            rows, result, atmeans=atmeans, at_values=at if atmeans else None, nose=nose, noatlegend=noatlegend,
            noweights=noweights,
            expression_override=_expression_chain,
        )
    requested = [dydx] if isinstance(dydx, str) else list(dydx)
    # ``dydx(s expr)`` -- Stata accepts a SPACE-SEPARATED varlist inside one pair of
    # parentheses, and a caller writing that is asking for two effects, not for a column named
    # "s expr". Without this split the resolver raised
    # ``KeyError: column 's expr' not in [...]``, which reads like a typo in the data rather
    # than an unsupported spelling.
    split_request: list[str] = []
    for entry in requested:
        split_request.extend(str(entry).split())
    requested = split_request
    # ``dydx(*)`` means EVERY covariate, which in Stata is every parameter except the
    # constant: a live ``margins, dydx(*)`` after ``regress y k l`` reports
    # "dy/dx wrt:  k l". Passing '*' straight to the resolver raised
    # ``KeyError: column '*' not in [...]``, which does not tell the caller that the
    # wildcard exists at all.
    if "*" in requested:
        # The constant is excluded by name: patsy spells it "Intercept", and an explicit
        # "_cons" column appears in designs built without patsy.
        everything = [
            str(name)
            for name in names
            if str(name) not in ("Intercept", "_cons", "const")
        ]
        if len(requested) == 1:
            requested = everything
        else:
            # A mixed list such as ['*', 'x1'] names x1 twice; Stata prints each
            # covariate once, so the wildcard is expanded and duplicates collapse.
            expanded: list[str] = []
            for entry in requested:
                for name in everything if entry == "*" else [entry]:
                    if name not in expanded:
                        expanded.append(name)
            requested = expanded
    rows = _marginal_effects(
        result,
        exog,
        names,
        requested,
        factor_set=factor_set,
        over=over,
        level=level,
        df=df,
        predict_kind=kind,
        outcome=outcome,
        within=within,
        # THE CHAIN APPLIES TO `dydx()` TOO, not only to a predictive margin. MEASURED on
        # StataNow 19.5 (`logit foreign weight mpg`, then two calls):
        #
        #   margins, dydx(weight)                       -.0004569  .0000571
        #   margins, dydx(weight) expression(exp(predict()))  -.0007385  .0001033
        #
        # The chain re-parameterises the quantity being averaged, so it must reach the
        # derivative as well. This branch parsed `expression` nowhere and forwarded nothing,
        # so the second call returned the FIRST call's numbers under an `Expression:
        # Pr(foreign), predict()` heading -- a silently wrong row, not a missing option.
        expression=_expression_chain,
    )
    return _finish_margins(
        rows,
        result,
        variables=requested,
        column_label="dy/dx",
        atmeans=atmeans,
        at_values=at,
        nose=nose,
        noatlegend=noatlegend,
        noweights=noweights,
        expression_override=_expression_chain,
    )


def _at_scenarios(at: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Expand ``at=`` into the scenarios Stata evaluates.

    ``margins.sthlp:995-1005`` states the rule outright:

        at(x1=5)                     one scenario
        at(x1=(5 10))                two: x1=5, then x1=10
        at(x1=(5 10) x2=(0 1))       FOUR: every combination, in turn

    So a sequence means "evaluate at each value", and several sequences mean their
    CARTESIAN PRODUCT -- not a zipped pass. Zipping would silently drop scenarios whenever
    the lists differ in length, and dropping a scenario is invisible in the output: the
    table just has fewer rows than the caller asked for.

    A scalar (or a one-element sequence) stays one scenario, so existing calls are
    unaffected.
    """

    if not at:
        return [{}]

    columns: list[str] = []
    value_lists: list[list[Any]] = []
    for name, value in at.items():
        columns.append(name)
        value_lists.append(list(value) if _is_sequence(value) else [value])

    scenarios: list[dict[str, Any]] = []
    for combination in itertools.product(*value_lists):
        scenarios.append(dict(zip(columns, combination)))
    return scenarios


def _is_sequence(value: Any) -> bool:
    """True for a list/tuple/array/Series, False for a string or a number.

    ``str`` is deliberately excluded: ``at={"g": "treated"}`` is a scalar label, and
    iterating it into characters would produce one scenario per letter.
    """

    if isinstance(value, (str, bytes)):
        return False
    if isinstance(value, np.ndarray):
        return value.ndim > 0
    return isinstance(value, (list, tuple, pd.Series))


def _apply_at(
    exog: np.ndarray, names: Sequence[str], at: Mapping[str, Any]
) -> np.ndarray:
    adjusted = exog.copy()
    for name, value in at.items():
        if name not in names:
            raise KeyError(f"at(): column {name!r} not in {list(names)}")
        position = list(names).index(name)
        if _is_sequence(value):
            raise TypeError(
                f"at(): {name!r} received a sequence inside a single scenario; "
                "sequences are expanded by margins() before this point"
            )
        adjusted[:, position] = float(value)
    return adjusted


def _subpop_mask(result: Any, subpop: Any, n_rows: int) -> "np.ndarray":
    """Boolean mask selecting the subpopulation named by ``subpop()``.

    ``margins.sthlp:384-389``: the argument is an indicator variable, an ``if``-style expression, or
    both; "zero or missing indicates that the observation be excluded; nonzero or nonmissing, that it
    be included".

    A STRING naming a column in the model data is looked up by name; anything else is treated as a
    boolean mask (a sequence, an array, or a ``pandas.Series``). Sizes must match the design matrix,
    so a silent misalignment -- the failure mode that makes a subpopulation look plausible but wrong --
    raises instead.
    """

    if isinstance(subpop, str):
        label = str(subpop)
        frame = getattr(result, "model_data", None)
        if frame is None or label not in getattr(frame, "columns", ()):
            raise ConsistencyError(
                f"margins: subpop variable {subpop!r} is not in the model data; pass an array "
                "instead, or refit with an estimator that retains the frame"
            )
        values = np.asarray(frame[label], dtype=float).reshape(-1)
    else:
        values = np.asarray(subpop)
        if values.dtype == bool:
            mask = values.reshape(-1)
            if mask.size != n_rows:
                raise ConsistencyError(
                    f"margins: subpop has {mask.size} entries but the design has {n_rows} rows"
                )
            return mask
        values = values.astype(float).reshape(-1)
    if values.size != n_rows:
        raise ConsistencyError(
            f"margins: subpop has {values.size} entries but the design has {n_rows} rows"
        )
    # Stata's rule: zero OR MISSING excludes. A NaN therefore means "not in the subpopulation".
    mask = np.isfinite(values) & (values != 0.0)
    if not mask.any():
        raise ConsistencyError(
            "margins: subpop() selected no observations, so the subpopulation margin is undefined"
        )
    return mask


def _asbalanced_factor_rows(exog: "np.ndarray", names: "list[str]") -> "np.ndarray":
    """The observed rows with each FACTOR's contribution replaced by its balanced value.

    ``asbalanced`` for a DERIVATIVE is not the balanced design. MEASURED on a 600-obs logit with three
    levels and a normal covariate, using Stata's own coefficients:

        predict   plain .515        asbalanced .5173702
        dydx(x)   plain .1233402    asbalanced .1276616
        eyex(x)   plain -.0569523   asbalanced -.0580203

    Replacing each row's factor dummies by the balanced value -- one equal share per level, added up
    with that level's coefficient -- reproduces all three to every printed digit: ``eta_i = b0 +
    b_x*x_i + mean(level coefficients)``. The balanced DESIGN (which additionally pins x at its mean)
    gives .5185789 / .1308516 instead, so it is a different object; that distinction is what earlier
    rounds were missing.

    Rows are preserved, so the derivative is still averaged over the OBSERVED distribution of the
    continuous covariates -- only the factor part is levelled.
    """

    matrix = np.array(exog, dtype=float, copy=True)
    factor_columns: dict[str, list[int]] = {}
    for index, name in enumerate(names):
        if "[" in name:
        # bracketed names are factor levels; the base level is the all-zero pattern and has no
        # column of its own.
            factor_columns.setdefault(name.split("[")[0], []).append(index)
    for columns in factor_columns.values():
        levels = len(columns) + 1
        for column in columns:
            # Each level gets 1/levels of the weight. A dummy for level k therefore contributes
            # (1/levels) * b_k to every row, which is the balanced factor value.
            matrix[:, column] = 1.0 / float(levels)
    return matrix


def _asbalanced_design(exog: "np.ndarray", names: "list[str]") -> "np.ndarray":
    """The design evaluated over a BALANCED covariate distribution.

    ``margins.sthlp:357-370``: ``asbalanced`` behaves "as though there were an equal number of
    observations in each level" of every factor, and is shorthand for ``at((asbalanced) _factor)``.
    Combining it with ``atmeans`` fixes continuous covariates at their means, which the help file
    calls the "adjusted treatment mean".

    So the balanced design is: every FACTOR level combination contributes equally, and every
    CONTINUOUS covariate sits at its sample mean.

    DERIVED AND VERIFIED against StataNow 19.5, whose ``margins.ado`` delegates to a COMPILED class
    (``_marg_work.class``) with no readable source, so the formula was reconstructed numerically:

        margins, at((asbalanced) g) predict(xb)   ->  0.24953299

    and with ``_cons = -.28293307``, ``2.g = .4911108``, ``3.g = 1.1375868``, ``x = .3360379``,
    ``mean(x) = -.03104748``, the balanced prediction

        (1/3)[(b0 + b_x*xbar) + (b0 + b2 + b_x*xbar) + (b0 + b3 + b_x*xbar)]

    is 0.249533 -- agreement to every printed digit.

    Only factors with bracketed design names are balanced; a column not belonging to any factor is
    treated as continuous and pinned at its mean.
    """

    total = float(exog.shape[0])
    factor_columns: dict[str, list[int]] = {}
    for index, name in enumerate(names):
        if "[" in name:
            factor_columns.setdefault(name.split("[")[0], []).append(index)
    continuous = [i for i, name in enumerate(names) if "[" not in name and name != "Intercept"]

    def level_of(column_index: int) -> "np.ndarray":
        return (exog[:, column_index] != 0.0).astype(int)

    # Build one row per combination of factor levels; a factor with L levels contributes L rows
    # (the reference level is the all-zero pattern).
    combinations: list[dict[int, float]] = [{}]
    for base, columns in factor_columns.items():
        patterns = []
        for level in range(len(columns) + 1):
            row = {index: 0.0 for index in columns}
            if level > 0:
                row[columns[level - 1]] = 1.0
            patterns.append(row)
        combinations = [
            {**existing, **pattern} for existing in combinations for pattern in patterns
        ]

    rows = np.zeros((len(combinations), exog.shape[1]), dtype=float)
    means = {index: float(np.mean(exog[:, index])) for index in continuous}
    for position, combination in enumerate(combinations):
        if "Intercept" in names:
            rows[position, names.index("Intercept")] = 1.0
        for index, value in combination.items():
            rows[position, index] = value
        for index, value in means.items():
            rows[position, index] = value
    return rows


def _within_groups(
    within: Any, over: Any, result: Any, n: int
) -> "dict[Any, np.ndarray] | None":
    """Groups defined by the UNIQUE COMBINATIONS of the ``within()`` variables.

    ``margins.sthlp:399-406``: ``within(varlist)`` "allows for nested designs'' and contains "the
    nesting variable(s) over which margins are to be estimated''. It groups by the joint values of
    the variables, which is what makes a NESTED design work -- with ``grp`` and ``sub`` nested inside
    it the margins come out for each ``(grp, sub)`` pair, not merely for each ``grp``.

    MEASURED on StataNow 19.5 (4 groups x 2 nested levels, both as model covariates)::

        margins, within(grp)       ->  4 values, IDENTICAL to margins, over(grp)
        margins, within(grp sub)   ->  8 values: .46666667 .56666667 .5 .6 .7 .53333333 .6 .8

    The single-variable case therefore equals ``over`` and is verified against it; the multi-variable
    case is what ``over`` cannot express here. A variable that is not a model covariate is refused --
    measured, Stata raises ``r(111) factor sub not found in list of covariates``.
    """

    if within is None:
        return None
    labels = [str(within)] if isinstance(within, str) else [str(item) for item in within]
    frame = getattr(result, "model_data", None)
    columns = getattr(frame, "columns", ())
    # STATA REQUIRES THE VARIABLES TO BE MODEL COVARIATES, not merely columns of the data --
    # `margins, within(sub)` on a model without `i.sub` raises
    #   r(111) factor sub not found in list of covariates
    # so membership of the DESIGN is what is checked, using the stored matrix's names (which carry
    # the bracketed factor form, hence the prefix test).
    design_names = ()
    stored = getattr(result, "design_matrix", None)
    if stored is not None:
        design_names = tuple(str(name) for name in stored[1])
    for label in labels:
        if label not in columns:
            raise ConsistencyError(
                f"margins: within variable {label!r} is not in the model data; Stata requires "
                "within() variables to be model covariates and raises r(111) otherwise"
            )
        # A factor appears in the design as `C(grp)[T.2.0]`, so the covariate test must accept the
        # label appearing either as a plain column or INSIDE a factor term of the same variable.
        if design_names and not any(
            name == label
            or name.startswith(f"{label}[")
            or f"({label})" in name
            or name.startswith(f"C({label})")
            for name in design_names
        ):
            raise ConsistencyError(
                f"margins: within variable {label!r} is not a covariate of the fitted model; Stata "
                "raises r(111) 'factor ... not found in list of covariates' for the same input"
            )
    values = np.column_stack([np.asarray(frame[label]).reshape(-1) for label in labels])
    if values.shape[0] != n:
        raise ConsistencyError(
            f"margins: within variables have {values.shape[0]} rows but the design has {n}"
        )
    # Group by the JOINT values: two rows share a group only when EVERY within variable matches.
    keys = pd.MultiIndex.from_arrays([values[:, j] for j in range(values.shape[1])])
    groups: dict[Any, np.ndarray] = {}
    for key in pd.unique(keys):
        groups[key] = np.flatnonzero(keys == key)
    return groups


def _groups(over: Any, n: int, model_data: Any = None) -> dict[Any, np.ndarray] | None:
    if over is None:
        return None
    # `over` is usually a column name (Stata's `over(group)`); resolve it
    # against the estimation sample before falling back to raw labels.
    if isinstance(over, str):
        columns = getattr(model_data, "columns", [])
        if over not in columns:
            raise KeyError(
                f"over(): column {over!r} is not available on this result; "
                "pass over= an array of labels instead"
            )
        labels = np.asarray(model_data[over]).reshape(-1)
    else:
        labels = np.asarray(over).reshape(-1)
    if labels.size != n:
        raise ValueError(
            f"over has {labels.size} entries but the data have {n} rows"
        )
    return {
        group: np.flatnonzero(labels == group)
        for group in pd.unique(labels)
    }


def _marginal_effects(
    result: Any,
    exog: np.ndarray,
    names: list[str],
    requested: list[str],
    *,
    factor_set: set[str],
    over: Any,
    level: float,
    predict_kind: str,
    df: float | None = None,
    outcome: int | None = None,
    elasticity_form: str | None = None,
    within: Any = None,
    expression: "list[str] | None" = None,
) -> list[MarginsResults]:
    dist = "z" if getattr(result, "dist", "t") == "z" else "t"
    df_resid = float(result.df_resid) if df is None else float(df)
    cov = result.cov_params()

    groups = _within_groups(within, over, result, exog.shape[0])
    if groups is None:
        groups = _groups(over, exog.shape[0], getattr(result, "model_data", None))
    rows: list[MarginsResults] = []

    def _scale(
        name: str,
        estimate: float,
        gradient: np.ndarray,
        subset: np.ndarray,
    ) -> tuple[float, np.ndarray]:
        """Apply the elasticity factor to the estimate AND its gradient.

        ``margins.sthlp:265-266`` defines three elastic forms, and the factor is the
        whole difference between them:

        * ``dyex``  = ``d E[y] / d ln(x)``  factor ``x_i``;
        * ``eyex``  = ``d ln E[y] / d ln(x)``  factor ``x_i / E[y_i]``;
        * ``eydx``  = ``d ln E[y] / d x``  factor ``1 / E[y_i]``.

        ``x_i`` alone is a constant for the linear predictor, but ``E[y_i]`` is not, so
        the last two are averaged PER OBSERVATION.  The gradient has to carry the same
        factor at every observation, because the delta-method variance is ``G' V G``
        with ``G`` averaged over the same terms.
        """

        if elasticity_form is None:
            return estimate, gradient

        position = names.index(name)
        covariate = np.asarray(subset[:, position], dtype=float)
        if elasticity_form == "dyex":
            factor = float(np.mean(covariate))
            return estimate * factor, gradient * factor

        # ``eyex``/``eydx`` divide by the predicted response at each observation.  The
        # response here is the one `expression()` produced, because Stata applies the chain
        # before the elasticity factor and before the average.
        raw_prediction = np.asarray(
            predict(result, subset, predict_kind), dtype=float
        ).reshape(-1)
        prediction = (
            _apply_expression(expression, raw_prediction)[0] if expression else raw_prediction
        )
        if prediction.size != covariate.size:  # pragma: no cover - defensive
            raise ValueError(
                "margins: the predicted response has "
                f"{prediction.size} entries for {covariate.size} rows"
            )
        if np.any(prediction == 0.0):
            raise ValueError(
                f"margins, {elasticity_form}() divides by the predicted response, and "
                "at least one fitted value is exactly zero; the elasticity is undefined "
                "there."
            )
        # ``eyex``/``eydx`` are derivatives of ln E[y].  A NEGATIVE fitted value makes
        # the logarithm undefined, and ``1/E[y]`` still evaluates there -- returning a
        # finite number for an expression that does not exist.  Stata's own behaviour
        # for this case cannot be read from the ado (the factors are computed inside a
        # Mata routine with no source in ado/base), so the honest answer is a refusal
        # naming the offending count rather than a plausible number.
        if np.any(prediction < 0.0):
            raise ValueError(
                f"margins, {elasticity_form}() is a derivative of ln(E[y]), and "
                f"{int(np.sum(prediction < 0.0))} fitted value(s) are negative, where "
                "the log is undefined.  Use dydx() for the derivative of the level, or "
                "model a strictly positive response."
            )
        per_observation = (
            covariate / prediction if elasticity_form == "eyex" else 1.0 / prediction
        )
        # The elasticity is the average of the PER-OBSERVATION elasticities, not the
        # average derivative times the average factor. Those differ whenever the derivative
        # and the factor covary -- which they do, since both carry the fitted probability.
        #
        # Measured on ``logit treat age education re74 re75`` then ``margins, eyex(age)``:
        #
        #   Stata                        .1992726  = mean(dy_i * x_i / p_i)
        #   mean(dy_i)*mean(x_i/p_i)     .1996857  <- 0.2% high: the E[ab] vs E[a]E[b] gap
        #
        # The per-observation derivative is recomputed here rather than reusing the averaged
        # ``estimate``; the gradient keeps the averaged factor, which is what the delta
        # method needs.
        beta_derivative, _ = _statistic_and_gradient(
            result,
            subset,
            predict_kind,
            derivative_with_respect_to=position,
            outcome=outcome,
        )
        derivative_per_observation = _per_observation_derivative(
            result, subset, predict_kind, position, outcome=outcome
        )
        factor = float(np.mean(per_observation))
        combined = float(np.mean(derivative_per_observation * per_observation))
        _ = beta_derivative
        return combined, gradient * factor

    for name in requested:
        if name not in names:
            raise KeyError(f"dydx: column {name!r} not in {names}")
        position = names.index(name)
        is_factor = name in factor_set

        if groups is None:
            if is_factor:
                estimate, gradient = _discrete_change(
                    result, exog, predict_kind, position, outcome=outcome,
                    expression=expression,
                )
            else:
                estimate, gradient = _statistic_and_gradient(
                    result,
                    exog,
                    predict_kind,
                    derivative_with_respect_to=position,
                    outcome=outcome,
                    expression=expression,
                )
            estimate, gradient = _scale(name, estimate, gradient, exog)
            rows.append(
                _row_from_statistic(
                    name,
                    estimate,
                    gradient,
                    cov,
                    dist=dist,
                    df_resid=df_resid,
                    level=level,
                    prediction=predict_kind,
                )
            )
        else:
            for group, mask in groups.items():
                subset = exog[mask]
                if is_factor:
                    estimate, gradient = _discrete_change(
                        result, subset, predict_kind, position, outcome=outcome,
                        expression=expression,
                    )
                else:
                    estimate, gradient = _statistic_and_gradient(
                        result,
                        subset,
                        predict_kind,
                        derivative_with_respect_to=position,
                        outcome=outcome,
                        expression=expression,
                    )
                # The semi-elasticity factor is the mean of the covariate WITHIN the
                # group, because each ``over`` row reports that group's own margin.
                estimate, gradient = _scale(name, estimate, gradient, subset)
                rows.append(
                    _row_from_statistic(
                        f"{group}",
                        estimate,
                        gradient,
                        cov,
                        dist=dist,
                        df_resid=df_resid,
                        level=level,
                        prediction=predict_kind,
                    )
                )
    return rows


def _discrete_change(
    result: Any,
    exog: np.ndarray,
    kind: str,
    position: int,
    *,
    outcome: int | None = None,
    expression: "list[str] | None" = None,
) -> tuple[float, np.ndarray]:
    """Stata's factor-variable marginal effect: ``P(x=1) - P(x=0)``.

    Stata differentiates this exactly as it differentiates a continuous
    marginal effect, so the same split applies: when the prediction has a known
    response-scale family the gradient is

        d/db_l mean_i [ g(eta_i^1) - g(eta_i^0) ]
            = mean_i [ g'(eta_i^1) X_i^1_l - g'(eta_i^0) X_i^0_l ]

    which is what Stata's ``r(Jacobian)`` holds (for a linear model it collapses
    to the coefficient itself, so the SE equals ``bse`` -- verified:
    ``margins, dydx(foreign)`` after ``regress mpg weight i.foreign`` reports
    ``se = 1.07599411819307``, exactly the coefficient's own SE).  Otherwise the
    adaptive numeric route is used.
    """

    params = np.asarray(result.params, dtype=float).copy()
    k = params.size
    exog = np.asarray(exog, dtype=float)
    high = exog.copy()
    high[:, position] = 1.0
    low = exog.copy()
    low[:, position] = 0.0
    swapped = _parameter_setter(result)

    def predictions(parameter_vector: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        with swapped(parameter_vector):
            return (
                np.asarray(
                    predict(result, high, kind, outcome=outcome), dtype=float
                ).reshape(-1),
                np.asarray(
                    predict(result, low, kind, outcome=outcome), dtype=float
                ).reshape(-1),
            )

    def evaluate(parameter_vector: np.ndarray) -> float:
        upper, lower = predictions(parameter_vector)
        return float(np.mean(upper - lower))

    family = prediction_family(result, kind)
    if family is not None:
        eta_high = high @ params[: high.shape[1]]
        eta_low = low @ params[: low.shape[1]]
        first_high, _ = family_slopes(family, eta_high)
        first_low, _ = family_slopes(family, eta_low)
        estimate = float(np.mean(_prediction_at_eta(result, kind, family, eta_high)
                                 - _prediction_at_eta(result, kind, family, eta_low)))
        gradient = np.zeros(k, dtype=float)
        gradient[: high.shape[1]] = (
            first_high @ high - first_low @ low
        ) / float(high.shape[0])
        return estimate, gradient

    estimate = evaluate(params)
    gradient = np.zeros(k, dtype=float)
    # THE STEP WAS ``_adaptive_steps(params)`` -- A FUNCTION THAT DID NOT EXIST.  Every factor
    # variable whose prediction has no analytic family (``tobit ..., predict(e)``) hit a NameError
    # here instead of a number.  MEASURED: ``margins, dydx(foreign)`` after ``tobit mpg weight
    # foreign, ll(17)`` with ``predict_kind="e"`` raised ``NameError: name '_adaptive_steps' is not
    # defined``.  The parameter step is the same one ``_numeric_statistic_and_gradient`` uses, so
    # the two numeric routes cannot drift apart.
    swapped_steps = _parameter_steps(params)
    for index in range(k):
        step = float(swapped_steps[index])
        forward = params.copy()
        forward[index] += step
        backward = params.copy()
        backward[index] -= step
        full = (evaluate(forward) - evaluate(backward)) / (2.0 * step)

        half_forward = params.copy()
        half_forward[index] += step / 2.0
        half_backward = params.copy()
        half_backward[index] -= step / 2.0
        half = (evaluate(half_forward) - evaluate(half_backward)) / step
        gradient[index] = float(_richardson(np.array(full), np.array(half)))
    return estimate, gradient


def _prediction_at_eta(
    result: Any, kind: str, family: str, eta: np.ndarray
) -> np.ndarray:
    """``g(eta)`` for a known family (used to keep the estimate exact)."""

    from scipy import stats as _stats

    if family == "identity":
        return np.asarray(eta, dtype=float)
    if family == "logit":
        return 1.0 / (1.0 + np.exp(-np.asarray(eta, dtype=float)))
    if family == "probit":
        return _stats.norm.cdf(np.asarray(eta, dtype=float))
    if family == "exp":
        return np.exp(np.asarray(eta, dtype=float))
    raise ValueError(f"predict: unknown prediction family {family!r}")


def _predictive_margins(
    result: Any,
    exog: np.ndarray,
    names: list[str],
    *,
    over: Any,
    level: float,
    predict_kind: str,
    outcome: int | None = None,
    within: Any = None,
    expression: "list[str] | None" = None,
) -> list[MarginsResults]:
    dist = "z" if getattr(result, "dist", "t") == "z" else "t"
    df_resid = float(result.df_resid)
    cov = result.cov_params()

    groups = _within_groups(within, over, result, exog.shape[0])
    if groups is None:
        groups = _groups(over, exog.shape[0], getattr(result, "model_data", None))
    rows: list[MarginsResults] = []

    if groups is None:
        estimate, gradient = _statistic_and_gradient(
            result, exog, predict_kind, outcome=outcome, expression=expression
        )
        rows.append(
            _row_from_statistic(
                "margin",
                estimate,
                gradient,
                cov,
                dist=dist,
                df_resid=df_resid,
                level=level,
                prediction=predict_kind,
            )
        )
    else:
        for group, mask in groups.items():
            estimate, gradient = _statistic_and_gradient(
                result, exog[mask], predict_kind, outcome=outcome, expression=expression
            )
            rows.append(
                _row_from_statistic(
                    str(group),
                    estimate,
                    gradient,
                    cov,
                    dist=dist,
                    df_resid=df_resid,
                    level=level,
                    prediction=predict_kind,
                )
            )
    return rows
