"""Estimation-sample summary: Stata's ``estat summarize``.

Stata's ``estat summarize`` "summarizes the variables used by the command and
automatically restricts the sample to the estimation sample; it also summarizes
the weight variable and cluster structure, if specified"
(``estat_summarize.sthlp``).  The table columns are fixed by
``estat_summ.ado:706-710``:

    Variable |  Obs  Mean  Std. dev.  Min  Max  [Label]

Two weight details come from ``estat_summ.ado:206-233``:

* ``pweight`` is treated as ``aweight``, because for ``summarize`` that
  "produces okay mean and std. dev.";
* only ``fweight`` changes the reported ``Obs`` -- "a, i, and p weights do not
  change N".

The cluster block (``Obs per cluster: min = ...``) is printed when the model has
a cluster variable; ``estat_summ.ado:680-690``.

westata carries the estimation sample on the result only for estimators that
retained ``model_data``; the response and fitted values are always present, so
the response is always summarizable, while the regressors depend on that
retention.  Passing ``data=`` explicitly covers the rest.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
import pandas as pd
from westata.postestimation.names import is_constant_name

#: The constant-name test lives in `names.py` (R6.1).
_is_constant = is_constant_name

__all__ = ["SummarizeResults", "estat_summarize"]




def _summary_of_a_non_numeric_column(column: Any) -> dict[str, float]:
    """A row for a variable whose values are not numeric (a factor or string).

    Stata's ``estat summarize`` reports the UNDERLYING variable rather than its dummy
    expansion (``estat_summarize.sthlp:38`` refers to factor-variable labelling, which
    is about how the row is NAMED).  It cannot compute a mean of a string, so the
    numeric cells are blank and only ``Obs`` is filled.

    Returning a row rather than raising keeps the rest of the table: a caller asking
    for several variables should not lose all of them because one is categorical.
    """

    values = np.asarray(column.to_numpy(), dtype=object).reshape(-1)
    observed = sum(1 for value in values if value is not None and not _is_missing(value))
    return {
        "obs": float(observed),
        "mean": float("nan"),
        "sd": float("nan"),
        "min": float("nan"),
        "max": float("nan"),
    }


def _is_missing(value: Any) -> bool:
    """Whether a raw cell counts as missing for the observation tally."""

    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):  # pragma: no cover - exotic array-like cell
        return False


def _weighted_summary(
    values: np.ndarray, weights: np.ndarray | None, *, weight_type: str | None
) -> dict[str, float]:
    """One row of ``summarize``: obs, mean, sd, min, max.

    ``Obs`` follows ``estat_summ.ado:222-233``: only ``fweight`` changes it
    ("a, i, and p weights do not change N"), because ``fweight`` is literal
    replication.

    ``mean`` is the weighted mean.  For ``sd`` this module uses the
    **frequency/replication** variance ``sum(w (x-mean)^2) / (sum(w) - 1)``,
    which is exactly what ``fweight`` replication produces.  For ``aweight`` /
    ``pweight`` / ``iweight`` Stata's ``summarize`` documents the variance as
    computed from the same weighted sums; the two conventions differ only in the
    denominator, and on a constant weight they differ by a few percent.  Rather
    than claim Stata-identical digits under analytic weights, callers who need
    to quote an ``aweight`` standard deviation should compare it in Stata --
    ``e()`-level conformance for weighted *descriptives* was not part of the
    sweep, so no evidence level is claimed here.
    """

    values = np.asarray(values, dtype=float).reshape(-1)
    finite = np.isfinite(values)
    if weights is None:
        sample = values[finite]
        obs = float(sample.size)
        if sample.size == 0:
            return {
                "obs": 0.0,
                "mean": float("nan"),
                "sd": float("nan"),
                "min": float("nan"),
                "max": float("nan"),
            }
        mean = float(sample.mean())
        sd = float(sample.std(ddof=1)) if sample.size > 1 else float("nan")
        return {
            "obs": obs,
            "mean": mean,
            "sd": sd,
            "min": float(sample.min()),
            "max": float(sample.max()),
        }

    weights = np.asarray(weights, dtype=float).reshape(-1)
    keep = finite & np.isfinite(weights) & (weights > 0.0)
    sample = values[keep]
    w = weights[keep]
    if sample.size == 0:
        return {
            "obs": 0.0,
            "mean": float("nan"),
            "sd": float("nan"),
            "min": float("nan"),
            "max": float("nan"),
        }
    total_weight = float(w.sum())
    kind = str(weight_type or "").strip().lower()

    # aweight/pweight/iweight are normalised to ``sum(w) = N`` before any
    # variance is formed.  That is Stata's rule and the package already encodes
    # it in ``westata.data.weights.normalize_weights``: "aweight and pweight are
    # both normalized so that the weights sum to N".  Every ESTIMATOR follows it,
    # which is why an aweighted fit's standard errors do not change when the user
    # rescales their weights.
    #
    # The descriptive table used to consume the RAW weights, so its standard
    # deviation moved with the scale (measured 1.8531 at w, 1.8507 at 7w) while
    # the mean correctly did not.  Same weight type, two conventions -- an
    # internal inconsistency rather than an open question about Stata.
    #
    # ``fweight`` is different: it means literal replication, so its weights are
    # not rescaled and ``Obs`` becomes ``sum(w)``.
    if kind in ("aweight", "pweight", "iweight") and total_weight > 0.0:
        w = w * (sample.size / total_weight)
        total_weight = float(w.sum())

    mean = float(np.sum(w * sample) / total_weight)

    # Variance = sum(w (x-mean)^2) / (sum(w) - 1).  For fweight this is the
    # ddof=1 variance of the expanded sample; for the analytic weights above it
    # runs on the normalised weights, so
    #
    #     Var_w / Var_unw = c(N-1)/(cN-1)
    #
    # for a constant weight ``c`` (verified in tests), and a rescale of the input
    # weights leaves the result unchanged.
    if total_weight > 1.0:
        variance = float(np.sum(w * (sample - mean) ** 2) / (total_weight - 1.0))
        sd = float(np.sqrt(variance))
    else:
        sd = float("nan")
    obs = total_weight if kind == "fweight" else float(sample.size)
    return {
        "obs": obs,
        "mean": mean,
        "sd": sd,
        "min": float(sample.min()),
        "max": float(sample.max()),
    }



def _stata_g(value: float, width: int = 9) -> str:
    """Stata's column format for these statistics: leading zero dropped, seven figures.

    THE WIDTH IS NINE, NOT EIGHT. Eight reproduced every cell of the sample this was built
    from, but that sample's means were all comfortably away from zero:

        .3594333   8 chars at 7 significant figures
        .0657905   9 chars -- 8 gave 6 figures, so the back-off fired and printed 6
        .0083425   10 chars

    Checking against two more samples found means like -.0205176 and -.0096412, which are nine
    characters at seven figures and eight at six. Under `width = 8` those lost their last digit:

        Stata    -.0205176        package  -.020518
        Stata    -.0096412        package  -.009641

    so the back-off fires whenever a value needs a ninth character, and Stata has no such
    limit -- it prints seven significant figures and the column is wide enough. Nine is the
    smallest width that matches all seven measured values.
    """

    number = float(value)
    # THE RULE SPLITS AT 1. At or above it Stata prints seven SIGNIFICANT figures; below it,
    # seven DECIMALS with the zeros trimmed -- which is why a small mean stays in fixed point
    # instead of becoming an exponent, and why a mid-range value still rounds.
    #
    #     value         Stata        %.7f            %.7g
    #     5.6867388     5.686739     5.6867388      5.686739
    #     7.0510001     7.051        7.0510001      7.051
    #     0.00102022    .0010202     .0010202       .00102022
    #     0.0000567     .0000567     .0000567       5.67e-05
    #
    # AND BELOW 1e-7 IT SWITCHES TO AN EXPONENT with two mantissa digits -- -1.32e-07, where
    # seven decimals would print the useless -.0000001. Twelve values across four sample
    # scales match under this split; either rule alone reproduces only part of them.
    # BELOW 1e-5 STATA USES AN EXPONENT. Measured on one sample carrying four magnitudes, so
    # the boundary is bracketed from both sides in a single table:
    #
    #     value          Stata        form
    #     -6.12e-06      -6.12e-06    exponent
    #      0.0000101     .0000101     fixed
    #     -1.38e-07      -1.38e-07    exponent
    #      0.0001069     .0001069     fixed
    #
    # Width alone cannot decide it: -.0000061 is nine characters after the leading zero goes
    # and -.0000001 is the same length, yet Stata prints one as an exponent and the other as
    # a decimal too short to read. The magnitude is what separates them.
    if 0 < abs(number) < 1e-5:
        return _two_place_exponent("%.2e" % number)
    if abs(number) < 1:
        fixed = ("%.7f" % number).rstrip("0")
        if fixed.endswith("."):
            fixed = fixed[:-1]
        if fixed.startswith("0."):
            fixed = fixed[1:]
        elif fixed.startswith("-0."):
            fixed = "-" + fixed[2:]
        if fixed and len(fixed) <= width:
            return _two_place_exponent(fixed)
    for digits in range(7, 0, -1):
        text = f"{number:.{digits}g}"
        if text.startswith("0."):
            text = text[1:]
        elif text.startswith("-0."):
            text = "-" + text[2:]
        if len(text) <= width:
            return _two_place_exponent(text)
    return _two_place_exponent(f"{number:.1g}")


def _two_place_exponent(text: str) -> str:
    """Give a scientific-notation string TWO mantissa digits, as Stata prints it.

    Measured on a `summarize` of a column whose mean is tiny:

        3.33e-13    1.00e-12    -1.87e-09    3.33e-21

    never `1e-12`. Python's `%.3g` drops the trailing zeros, so the mantissa has to be padded back to
    two decimals -- the same shape as the coefficient tables, where a bare `1` is written `1.00`.
    An exact zero is NOT converted: Stata prints `0` there, measured separately.
    """

    if "e" not in text and "E" not in text:
        return text
    mantissa, _, exponent = text.partition("e")
    if not exponent:
        mantissa, _, exponent = text.partition("E")
    sign = ""
    if mantissa.startswith("-"):
        sign, mantissa = "-", mantissa[1:]
    whole, _, fraction = mantissa.partition(".")
    fraction = (fraction + "00")[:2]
    return f"{sign}{whole}.{fraction}e{exponent}"


class SummarizeResults:
    """The ``estat summarize`` table: estimation-sample descriptives.

    Returned by :func:`estat_summarize`. ``str()`` reproduces Stata's
    ``Estimation sample <command>`` block, including the header, the
    ``Number of obs`` line, the ``Variable | Mean Std. dev. Min Max`` columns,
    optional variable labels, equation groups, and the cluster block.

    Attributes
    ----------
    table : DataFrame
        DataFrame indexed by variable with columns ``Obs``, ``Mean``,
        ``Std. Dev.``, ``Min``, ``Max``.
    n_obs : float
        The estimation-sample size (``e(N)``).
    clusters : dict or None
        Optional mapping describing the cluster structure: ``{"name", "n",
        "min", "avg", "max"}``.
    noheader : bool
        Whether the ``Number of obs`` header was suppressed (Stata
        ``, noheader``); column headings stay.
    labels : dict or None
        Variable name -> label mapping for the ``Label`` column (Stata
        ``, labels``); unlabelled variables show an empty cell.
    command : str
        The Stata command named in the header (e.g. ``"regress"``, ``"areg"``
        for an absorbed fit), set by the producing function.
    equation_groups : dict or None
        Variable name -> equation mapping (Stata ``, equation``); groups rows
        under ``depvar``/``_`` headings with rules between groups.

    See Also
    --------
    estat_summarize : Compute this result.
    westata.postestimation.summary_stats.summarize : The plain ``summarize``
        command over data (not restricted to the estimation sample).

    Notes
    -----
    Mirrors Stata's ``estat summarize`` (``estat_summarize.sthlp``;
    ``estat_summ.ado``). Stata restricts to the estimation sample and shows no
    ``Obs`` column (every row shares ``e(N)``); ``pweight`` is treated as
    ``aweight`` and only ``fweight`` changes ``Obs`` (``estat_summ.ado:206-233``).
    Table geometry and the leading blank line were measured against captured
    StataNow 19.5 output. The ``equation`` grouping and ``areg`` header name
    were also measured (``FEOLS``/``reghdfe`` -> ``areg`` in the heading).

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_summarize(model)  # Stata: estat summarize
        res.table, res.n_obs
    """

    #: ``command`` is the estimator name for the header line ("Estimation sample regress").
    #: It cannot sit beside ``__slots__`` as a class-level default -- Python rejects that --
    #: so it is initialised in ``__init__``.
    __slots__ = ("table", "n_obs", "clusters", "noheader", "labels", "command", "equation_groups")

    def __init__(
        self,
        table: pd.DataFrame,
        n_obs: float,
        clusters: Mapping[str, Any] | None = None,
        noheader: bool = False,
        labels: Mapping[str, str] | None = None,
        equation_groups: Mapping[str, str] | None = None,
    ) -> None:
        self.table = table
        self.n_obs = float(n_obs)
        self.clusters = dict(clusters) if clusters else None
        #: ``estat_summarize.sthlp:93``: "noheader suppresses the header".  In Stata
        #: that is the "Number of obs" line above the table; the COLUMN headings are
        #: part of the table and stay.
        self.noheader = bool(noheader)
        #: ``estat_summarize.sthlp:90``: "labels displays variable labels".  A mapping
        #: from variable name to label, or ``None`` when the caller supplied none.
        #: Variables without a label show an empty cell, which is what Stata does --
        #: inventing a label from the name would look like real metadata.
        if labels is None:
            self.labels = None
        elif isinstance(labels, Mapping):
            self.labels = dict(labels)
        else:
            # A bare truthiness test on an array raises "truth value ... is ambiguous",
            # which is how a shadowed parameter surfaced here once.  Naming the type
            # makes the mistake obvious instead of mysterious.
            raise TypeError(
                "estat summarize: labels must be a mapping of variable name to label; "
                f"got {type(labels).__name__}"
            )
        self.command = ""
        #: ``estat_summarize.sthlp:87``: "equation" groups the rows by the equation each
        #: variable belongs to. MEASURED on StataNow 19.5 (`regress y1 x1 x2` then
        #: `estat summarize, equation`): the response appears under a `depvar` heading and
        #: the regressors under `_`, with a `-------------+----------` rule between groups.
        #: ``None`` keeps the flat table, which is what the option-less command prints.
        self.equation_groups = (
            dict(equation_groups) if equation_groups else None
        )

    def __repr__(self) -> str:
        return (
            f"<SummarizeResults {len(self.table)} variables, N={self.n_obs:g}>"
        )

    def __str__(self) -> str:
        """Reproduce ``estat summarize`` exactly::

              Estimation sample regress                Number of obs =         30
              -------------------------------------------------------------------
                  Variable |         Mean      Std. dev.         Min          Max
              -------------+-----------------------------------------------------
               consumption |     .3594333      .0657905         .256         .548

        Differences from what westata printed before:

        * no header line naming the estimation command, so the Number of obs floated alone;
        * an ``Obs`` column Stata does not show (every row is the same count);
        * four-decimal formatting (``0.3594``) where Stata uses ``%9.0g`` (``.3594333``);
        * a 16-character name column where Stata uses 13.
        """

        if self.noheader:
            lines = [""]
        else:
            command = str(getattr(self, "command", "") or "").strip()
            title = f"  Estimation sample {command}".rstrip()
            lines = [
                "",
                # Stata places "Number of obs" at column 43 and right-aligns the value in
                # 11, giving a 69-character line. A 23-wide field pushed the label eight
                # columns right of where Stata prints it.
                f"{title:<43}{'Number of obs =':>15}{self.n_obs:>11,.0f}",
                # A BLANK line between the header and the rule -- measured in round 197. The
                # values were always right; the block was two lines short.
                "",
                "  " + "-" * 67,
            ]
        # Column widths measured from Stata's log: the name right-aligned in 14 (pipe
        # immediately after), then Mean 13, Std. dev. 15, Min 12, Max 13 -- 69 columns in
        # all. One column short moved "Std" off Stata's position 35 and shortened the rule.
        # Every column position measured from Stata's header: Mean at 25, Std. dev. at 35,
        # Min at 53, Max at 66, total width 69.
        header = (
            f"{'Variable':>14} |{'Mean':>13}{'Std. dev.':>15}"
            f"{'Min':>12}{'Max':>13}"
        )
        # ``estat_summarize.sthlp:90``: "labels displays variable labels".  The column is
        # appended AFTER the statistics so the numeric columns keep their positions --
        # inserting it beside the name would shift every other heading.
        if self.labels:
            header += f"  {'Label'}"
        lines.append(header)
        # Measured from Stata's log: 2 spaces + 13 dashes + "+" + 53 dashes = 69
        # characters, the same width as the header and the data rows.
        lines.append("  " + "-" * 13 + "+" + "-" * 53)
        # ``estat summarize, equation``: a heading per equation, with a rule between
        # groups. MEASURED from Stata: the heading is right-aligned in 14 like a variable
        # name, then " |"; the separator is "  " + 13 dashes + "+" + 53 dashes, the SAME
        # rule the column header uses.
        _previous_group: str | None = None
        for name, row in self.table.iterrows():
            # Stata prints ``.`` for a missing statistic, never ``nan``.  A
            # non-numeric variable has only ``Obs``; its numeric cells are missing.
            def _cell(value: float, width: int) -> str:
                """``%9.0g`` formatting: seven significant digits, leading zero dropped."""

                if value is None or not np.isfinite(value):
                    return ".".rjust(width)
                return _stata_g(value).rjust(width)

            rendered = (
                f"{str(name):>14} |{_cell(row['Mean'], 13)}"
                # Widths are measured from Stata's own rows. Std. Dev. needs 14 (the
                # header's extra column is absorbed by the label) and Min needs 13, not 12;
                # at 12 the row came out 68 characters instead of 69 and Min sat one column
                # left of Stata's position 52.
                f"{_cell(row['Std. Dev.'], 14)}{_cell(row['Min'], 13)}"
                f"{_cell(row['Max'], 13)}"
            )
            if self.labels:
                # An unlabelled variable gets an EMPTY cell.  Falling back to the name
                # would invent metadata the data does not carry.
                rendered += f"  {self.labels.get(str(name), '')}"
            if self.equation_groups is not None:
                group = str(self.equation_groups.get(str(name), ""))
                if group and group != _previous_group:
                    if _previous_group is not None:
                        lines.append("  " + "-" * 13 + "+" + "-" * 53)
                    lines.append(f"{group:>14} |")
                    _previous_group = group
            lines.append(rendered)
        if self.clusters:
            lines.extend(
                [
                    "",
                    f"Group variable: {self.clusters['name']}"
                    f"   Number of groups = {self.clusters['n']:.0f}",
                    f"Obs per group: min = {self.clusters['min']:.0f}"
                    f"   avg = {self.clusters['avg']:.1f}"
                    f"   max = {self.clusters['max']:.0f}",
                ]
            )
        # Stata CLOSES the table with a full rule; without it the block ended on the last data
        # row, one line short (round 197).
        lines.append("  " + "-" * 67)
        return "\n".join(lines)

    def to_frame(self) -> pd.DataFrame:
        """The summary table."""

        return self.table

    def to_dict(self) -> dict[str, dict[str, float]]:
        """Per-variable statistics keyed by name."""

        return {
            str(name): {
                "obs": float(row["Obs"]),
                "mean": float(row["Mean"]),
                "sd": float(row["Std. Dev."]),
                "min": float(row["Min"]),
                "max": float(row["Max"]),
            }
            for name, row in self.table.iterrows()
        }


def _estimation_frame(
    result: Any, data: pd.DataFrame | None, variables: Sequence[str] | None
) -> tuple[pd.DataFrame, list[str]]:
    """Resolve the estimation sample and the variables to summarize."""

    if data is not None:
        frame = data
    else:
        frame = getattr(result, "model_data", None)
        if frame is None:
            raise ValueError(
                "estat summarize needs the estimation-sample data, which this "
                "result did not retain; pass data= explicitly"
            )
    frame = frame.reset_index(drop=True)

    if variables is not None:
        wanted = [str(v) for v in variables]
        missing = [v for v in wanted if v not in frame.columns]
        if missing:
            raise ValueError(
                f"estat summarize: variable(s) {missing} not in the data; "
                f"available: {list(frame.columns)}"
            )
        return frame, wanted

    # Default: the response and the reported regressors.  Stata summarizes
    # ``e(depvar)`` first -- ``estat_summ.ado:86,96,503`` all begin from it.
    chosen: list[str] = []
    response_name = getattr(result, "response_name", None)
    if response_name is not None and response_name in frame.columns:
        chosen.append(str(response_name))

    if getattr(result, "design_matrix", None):
        _, names = result.design_matrix
        for name in names:
            if _is_constant(name):
                continue
            # patsy spells ``C(foreign)[T.Foreign]``; the source column is the
            # part before the bracket.
            candidate = str(name).split("[", 1)[0]
            candidate = candidate.replace("C(", "").rstrip(")")
            # MULTI-EQUATION fits prefix every coefficient with its equation --
            # ``mvreg y x1 = x2`` gives ``y:x2``/``y:_cons``/``x1:x2``/``x1:_cons``.
            # Comparing that directly against the frame columns matched nothing, so
            # ``chosen`` came out empty, the table had no columns, and the fixed
            # column selection raised a bare KeyError.  Stata summarizes the
            # responses and regressors, which are the parts after the colon.
            if candidate not in frame.columns and ":" in candidate:
                candidate = candidate.rsplit(":", 1)[1]
            if candidate in frame.columns and candidate not in chosen:
                chosen.append(candidate)

    # ``estat_summ.ado:15`` takes an equation list and summarizes every response,
    # so a multi-equation fit should start from its responses rather than from the
    # prefixed coefficient names alone.
    depvars = getattr(result, "depvar_names", None) or []
    if not depvars:
        # ``mvreg``/``sureg`` record them in e(outcomes)/e(depvar) instead of on an
        # attribute, and neither retains a design_matrix, so this is the only route
        # back to the data columns for those fits.
        e = getattr(result, "e", None) or {}
        outcomes = e.get("outcomes")
        if outcomes:
            depvars = list(outcomes)
        elif e.get("depvar"):
            depvars = str(e["depvar"]).split()
    for name in depvars:
        text = str(name)
        if text in frame.columns and text not in chosen:
            chosen.insert(0, text)

    # A multi-equation fit may have no design_matrix at all.  Its coefficient names
    # are ``equation:regressor`` pairs, so the EQUATION part identifies a response
    # and the remainder identifies a regressor.  ``sureg`` stores neither
    # e(depvar) nor e(eqnames), which is why this parse is the only route back.
    if not chosen or len(chosen) < 2:
        equation_names: list[str] = []
        for name in getattr(result, "param_names", []) or []:
            text = str(name)
            if ":" not in text:
                continue
            head, tail = text.rsplit(":", 1)
            if head and head not in equation_names:
                equation_names.append(head)
        for name in equation_names:
            if name in frame.columns and name not in chosen:
                chosen.insert(0, name)
        for name in getattr(result, "param_names", []) or []:
            candidate = str(name).rsplit(":", 1)[-1]
            if _is_constant(candidate):
                continue
            if candidate in frame.columns and candidate not in chosen:
                chosen.append(candidate)
    return frame, chosen


def estat_summarize(
    result: Any,
    *,
    data: pd.DataFrame | None = None,
    variables: Sequence[str] | None = None,
    weights: Any = None,
    weight_type: str | None = None,
    cluster: Any = None,
    cluster_name: str = "",
    noweights: bool = False,
    noheader: bool = False,
    labels: Mapping[str, str] | None = None,
    equation: bool = False,
) -> SummarizeResults:
    """Summarize the estimation sample; Stata ``estat summarize``.

    Stata's ``estat summarize`` "summarizes the variables used by the command
    and automatically restricts the sample to the estimation sample; it also
    summarizes the weight variable and cluster structure, if specified"
    (``estat_summ.ado``). Column headings are fixed by ``estat_summ.ado:706-710``.
    The weight variable itself is summarized UNWEIGHTED; all other variables use
    the estimation weights unless ``noweights``. Option mapping: Stata
    ``estat summarize, noweights noheader labels equation`` becomes
    ``noweights=True, noheader=True, labels=<mapping>, equation=True``.

    Parameters
    ----------
    result : fitted result
        The estimation result; provides ``model_data`` (or a retained design
        matrix / ``depvar``), ``nobs`` (``e(N)``) and any weight specification.
    data : DataFrame or None, optional
        The estimation-sample frame. Defaults to ``result.model_data``; must be
        supplied when the estimator did not retain one.
    variables : sequence of str or None, optional
        Variables to summarize. Defaults to the response plus the reported
        regressors (resolved from the design matrix / equation names).
    weights : array_like or None, optional
        Explicit observation weights; one entry per row. When omitted, the
        estimation weights from ``result.weight_spec`` are adopted, as Stata
        does. Must be supplied together with ``weight_type``.
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Stata's weight type. ``fweight`` inflates ``Obs`` to ``sum(w)`` and is
        literal replication; ``aweight``/``pweight``/``iweight`` do not change
        ``Obs`` (``estat_summ.ado:222-233``), and analytic weights are
        normalized to sum to N before the variance is formed. ``pweight`` is
        treated as ``aweight`` for the mean/SD. Enum source:
        ``westata.data.weights.WEIGHT_TYPES``.
    cluster : array_like or None, optional
        Cluster labels; one entry per row. Adds the ``Group variable`` /
        ``Obs per group`` block (``estat_summ.ado:680-690``).
    cluster_name : str, default=''
        Name shown for the cluster variable; defaults to ``"cluster"``.
    noweights : bool, default=False
        Stata's ``, noweights``: ignore the estimation weights entirely
        (``estat_summarize.sthlp:35``).
    noheader : bool, default=False
        Stata's ``, noheader``: suppress the ``Number of obs`` header line; the
        column headings are part of the table and stay.
    labels : mapping or None, optional
        Stata's ``, labels``: variable name -> label mapping for a ``Label``
        column appended after the statistics. Unlabelled variables show an
        empty cell.
    equation : bool, default=False
        Stata's ``, equation``: group rows by equation, with a rule between
        groups (``estat_summarize.sthlp:87``).

    Returns
    -------
    SummarizeResults
        Carries ``table`` (Obs/Mean/Std. Dev./Min/Max per variable), ``n_obs``,
        and the optional ``clusters``; ``str()`` renders Stata's table and
        ``to_frame()``/``to_dict()`` expose the numbers.

    Raises
    ------
    ValueError
        The estimation data cannot be resolved, ``weights`` was given without
        ``weight_type``, a named variable is absent, weights/cluster labels do
        not match the row count, or no model variable could be mapped to the
        data.
    TypeError
        ``labels`` is not a mapping of variable name to label.

    See Also
    --------
    SummarizeResults : The returned table.
    westata.postestimation.summary_stats.summarize : Plain ``summarize`` over
        data.

    Notes
    -----
    Mirrors Stata's ``estat summarize`` (``estat_summarize.sthlp``;
    ``estat_summ.ado``). Weight rules are from ``estat_summ.ado:206-233``:
    ``pweight`` is treated as ``aweight`` and only ``fweight`` changes ``Obs``.
    The weight variable is summarized unweighted (``estat_summarize.sthlp:96-99``).
    Measured against captured StataNow 19.5 output: table geometry (69-character
    lines), the leading blank line, ``equation`` grouping (response under
    ``depvar``, regressors under ``_``), and the ``areg`` header for an absorbed
    fit. Analytic-weight SDs are computed from normalized weights; Stata-level
    conformance for weighted *descriptives* was not swept, so no exact-match
    claim is made there.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_summarize(model, equation=True)  # Stata: estat summarize, equation
        res.table
    """

    frame, chosen = _estimation_frame(result, data, variables)

    if weights is not None and weight_type is None:
        raise ValueError(
            "estat summarize: weights were supplied without weight_type; Stata "
            "never guesses the weight type"
        )

    # No explicit weights: use the ESTIMATION weights, exactly as
    # ``estat_summ.ado:208-231`` does.  Stata rebuilds the weight expression and
    # summarises with it, so an aweighted fit reports weighted means without the
    # caller restating the weights.  Reporting UNWEIGHTED statistics here would be
    # a silent difference from Stata -- and the caller has no way to tell.
    #
    # ``noweights`` (``estat_summarize.sthlp:35``: "ignore weights") suppresses that
    # automatic adoption.  Without it the option would be accepted and do nothing,
    # which is the failure shape round 138 found in ``estat gof, group()``: a
    # plausible table for the wrong request.
    weight_variable = ""
    if noweights:
        weights = None
        weight_type = None
    else:
        spec = getattr(result, "weight_spec", None)
        if weights is None and spec is not None:
            if getattr(spec, "weights", None) is not None:
                spec_weights = np.asarray(spec.weights, dtype=float)
                if spec_weights.size == len(frame):
                    weights = spec_weights
                    weight_type = getattr(spec, "weight_type", None)
        # The NAME of the weight variable, needed below: Stata summarises that
        # variable UNWEIGHTED (``estat_summarize.sthlp:96-99``).  ``weight_spec`` keeps
        # the VALUES but not the column name -- when the weights were passed as an
        # array there is no name to keep -- so the column is identified by matching its
        # values below.
        weight_variable = str(getattr(spec, "variable", "") or "") if spec else ""

    weight_values = None if weights is None else np.asarray(weights, dtype=float)
    if weight_values is not None and weight_values.size != len(frame):
        raise ValueError(
            f"estat summarize: {weight_values.size} weights for {len(frame)} rows"
        )

    # ``estat_summarize.sthlp:96-99``: "The default when weights are present is to
    # perform a weighted summarize on all variables except the weight variable itself.
    # An unweighted summarize is performed on the weight variable."
    #
    # Summarising the weight column WITH the weights is meaningless (it multiplies the
    # weights by themselves) and it disagreed with Stata: on a ``fweight`` fit whose
    # weights sum to 393 over 200 rows, ``w`` reported Obs=393 Mean=2.303 where Stata
    # reports Obs=200 Mean=1.965.

    rows: dict[str, dict[str, float]] = {}
    for name in chosen:
        column = frame[name]
        try:
            values = np.asarray(column.to_numpy(), dtype=float)
        except (TypeError, ValueError):
            # A factor/variable whose values are not numeric.  Stata's
            # ``estat summarize`` reports the UNDERLYING variable, not its dummy
            # expansion (``estat_summarize.sthlp:38`` mentions factor-variable
            # labelling, which is about naming the row).  Summarising the raw column
            # numerically is impossible, so the variable is reported with a count only
            # and the numeric statistics left blank -- the same shape Stata shows for
            # a string variable, rather than a crash that hides the whole table.
            values = None
        is_weight_column = bool(weight_variable) and str(name) == weight_variable
        if not is_weight_column and weight_values is not None and values is not None:
            # ``weight_spec`` carries no column name, so the weight variable is found by
            # its VALUES: a column equal to the weight vector IS the weight variable.
            # Without this the weight column was summarised with the weights, giving
            # Obs = sum(w) and Mean = sum(w^2)/sum(w) instead of Stata's raw counts.
            if values.size == weight_values.size and np.array_equal(values, weight_values):
                is_weight_column = True
        if values is None:
            rows[name] = _summary_of_a_non_numeric_column(column)
        elif is_weight_column:
            # ``estat_summarize.sthlp:98-99``: "An unweighted summarize is performed on
            # the weight variable."  Weighting the weight column by itself multiplies
            # each weight by its own value -- a number with no meaning.
            rows[name] = _weighted_summary(values, None, weight_type=None)
        else:
            rows[name] = _weighted_summary(
                values, weight_values, weight_type=weight_type
            )

    if not rows:
        # Reaching here means no variable could be mapped back to the data.  A
        # bare KeyError from the column selection below says nothing about why,
        # so name the actual problem.
        raise ValueError(
            "estat summarize: no variable of this model could be matched to a "
            f"column of the data (available: {list(frame.columns)}); pass "
            "variables= explicitly"
        )

    table = pd.DataFrame.from_dict(rows, orient="index")
    table = table.rename(
        columns={
            "obs": "Obs",
            "mean": "Mean",
            "sd": "Std. Dev.",
            "min": "Min",
            "max": "Max",
        }
    )
    table = table[["Obs", "Mean", "Std. Dev.", "Min", "Max"]]
    table.index = pd.Index(list(rows), name="Variable")

    clusters = None
    if cluster is not None:
        # NB: this local is called ``cluster_labels``, not ``labels``.  It used to be
        # ``labels`` and silently SHADOWED the ``labels=`` parameter, so passing
        # ``cluster=`` clobbered the variable labels and the constructor then tried to
        # ``dict()`` a numpy array.
        cluster_labels = np.asarray(cluster)
        if cluster_labels.size != len(frame):
            raise ValueError(
                f"estat summarize: {cluster_labels.size} cluster labels for "
                f"{len(frame)} rows"
            )
        _, counts = np.unique(cluster_labels, return_counts=True)
        clusters = {
            "name": cluster_name or "cluster",
            "n": float(counts.size),
            "min": float(counts.min()),
            "avg": float(counts.mean()),
            "max": float(counts.max()),
        }

    n_obs = float(result.nobs) if hasattr(result, "nobs") else float(len(frame))
    # ``estat summarize, equation``: group the rows by the equation each variable belongs
    # to. MEASURED on StataNow 19.5 (`regress y1 x1 x2`, then `estat summarize, equation`):
    # the response sits under "depvar" and every regressor under "_". Those are the two
    # headings Stata prints for a single-equation model; with no option the table is flat.
    _equation_groups = None
    if equation:
        _response_names = set()
        for _attribute in ("endog_names", "depvar", "response_name"):
            _value = getattr(result, _attribute, None)
            if isinstance(_value, str):
                _response_names.add(_value)
            elif _value:
                _response_names.update(str(item) for item in _value)
        _response = getattr(result, "depvar", None)
        if isinstance(_response, str):
            _response_names.add(_response)
        _equation_groups = {
            str(row_name): ("depvar" if str(row_name) in _response_names else "_")
            for row_name in table.index
        }
    built = SummarizeResults(
        table,
        n_obs,
        clusters,
        noheader=noheader,
        labels=labels,
        equation_groups=_equation_groups,
    )
    # Stata heads the table with "Estimation sample <command>"; the name comes from the fit
    # the summary was taken over, which the constructor does not otherwise receive.
    # THE HEADING NAMES THE STATAL COMMAND, which is not always this package's model name.
    # `FEOLS` reports `model_name = "reghdfe"` -- the backend it wraps -- while the Stata
    # command producing the same fit is `areg`, and that is what `estat summarize` prints:
    #
    #     Stata    '  Estimation sample areg                   Number of obs =        600'
    #     package  '  Estimation sample reghdfe                Number of obs =        600'
    #
    # The other estimators happen to share their Stata names, so only the absorbed regression
    # needs a mapping rather than a general table.
    _command_name = str(getattr(result, "model_name", "") or "") if result is not None else ""
    # ONLY THE COMMAND ITSELF, WITH ANY ", option" SUFFIX STRIPPED. This package's model_name
    # carries the estimation option ("xtlogit, re") while Stata's heading names just the
    # command:
    #
    #     xtlogit hi x, re      Stata '  Estimation sample xtlogit'
    #     xtreg y x, fe         Stata '  Estimation sample xtreg'
    #     xtreg y x, re         Stata '  Estimation sample xtreg'
    #
    # `areg` is reached through the absorbed fit, whose model_name is the BACKEND's.
    _command_name = _command_name.partition(",")[0].strip()
    if _command_name == "reghdfe":
        _command_name = "areg"
    built.command = _command_name
    return built
