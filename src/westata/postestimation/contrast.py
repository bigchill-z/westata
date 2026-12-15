"""ANOVA-style contrasts and pairwise comparisons of factor levels.

Targets Stata's ``[R] contrast`` and ``[R] pwcompare``.  Both commands operate
on *estimated marginal means* of a factor variable, so on a plain linear model
each reported quantity is a linear combination of the coefficients:

    contrast r.  level_j - reference          (j runs over non-reference levels)
    contrast g.  level_j - unweighted mean over all levels (j runs over all)
    contrast a.  level_j - level_{j+1}        (j runs over consecutive pairs)
    contrast h.  level_j - mean of subsequent levels
    pwcompare    level_j - level_i            (every pair with j > i)

Each row is evaluated with :func:`westata.postestimation.lincom.run_lincom`, so
the standard error is ``sqrt(L V L')``, the statistic is ``(L b) / se`` and the
interval uses the model's own reference distribution (``t`` with ``e(df_r)``, or
``z``).

Factor columns are recognised by their patsy name.  Treatment coding ends in
``[T.<level>]`` (``C(g, Treatment(reference='a'))[T.b]``, ``g[T.b]``) and
cell-means coding -- a model without an intercept, ``y ~ 0 + C(g)`` -- ends in
``[<level>]`` and estimates the level mean directly.  The reference level of a
treatment-coded factor has no column of its own: its coefficient is zero by
construction, so it is added back with weight zero.  That makes a reference
contrast reduce to the level's own coefficient, exactly as in Stata.

Unsupported requests include multiple-comparison (``m.``) contrasts,
contrasts of interaction terms, and factors coded with sum,
Helmert or any other non-treatment contrast (whose coefficients are already
contrasts of level means rather than level means).  A level set that cannot be
enumerated completely is an error too, never a silently shortened table.

Authoritative reference: ``[R] contrast`` and ``[R] pwcompare``.
"""

from __future__ import annotations

from westata._level import normalize_level

import re
from dataclasses import dataclass, replace
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import UnsupportedError
from westata.postestimation.lincom import LincomResults, run_lincom

__all__ = ["contrast", "pairwise_compare"]

#: ``C(g, Treatment(reference='a'))[T.b]`` / ``g[T.b]`` -> base + level.  The
#: greedy ``.+?`` plus the anchored ``]`` rejects interaction columns such as
#: ``C(g)[T.b]:x``, whose tail after the bracket is not the end of the name.
_FACTOR_COLUMN_RE = re.compile(r"^(?P<base>.+?)\[(?P<level>[^\]]+)\]$")

#: patsy prefixes its non-treatment coding columns with a one-letter code
#: (``[S.a]`` for sum, ``[H.b]`` for Helmert, ...).  Such a column is a contrast
#: of level means, not a level mean, so it cannot be weighted directly.
_CODING_PREFIX_RE = re.compile(r"^[A-Za-z]\.")

#: patsy spells the reference level inside the contrast call; used only as a
#: fallback when the estimation sample is not retained on the result.
_REFERENCE_RE = re.compile(
    r"reference\s*=\s*"
    r"(?P<reference>"
    r"'(?:[^'\\]|\\.)*'"
    r'|"(?:[^"\\]|\\.)*"'
    r"|[-+]?(?:\d+(?:\.\d*)?|\.\d+)"
    r")"
)

_CALL_RE = re.compile(r"^C\((?P<inner>.+)\)$", re.S)

#: Stata's short names for the contrasts this module can compute.
_METHODS: dict[str, str] = {"r": "reference", "g": "grand mean", "a": "adjacent", "h": "Helmert"}

#: Stata spellings that exist but are out of scope, with the reason.
_KNOWN_UNSUPPORTED_METHODS: dict[str, str] = {
    "m": "multiple-comparison",
}


@dataclass(frozen=True)
class _Factor:
    """A factor variable resolved against a result's design matrix (internal helper).

    Resolves a factor term to its design columns, full level set and reference
    level, so contrast/pwcompare can weight level means correctly.

    Attributes
    ----------
    variable : str
        The underlying data variable name.
    design_base : str
        The design-matrix prefix shared by the factor's columns.
    levels : list of str
        All levels, in Stata's report order (including the reference level).
    columns : mapping
        Level -> column position in the design matrix.
    reference : str or None
        The omitted (reference) level; ``None`` when none is omitted or unknown.
    complete : bool
        Whether the level set is known to be complete.
    column_names : mapping
        Level -> design column name, for readable expressions.
    """

    variable: str
    design_base: str
    levels: list[str]
    columns: Mapping[str, int]
    #: ``None`` when no level is omitted (no reference level available).
    reference: str | None
    #: Whether ``levels`` is known to list *every* level of the factor.
    complete: bool
    #: The design columns for each level, by name (for readable expressions).
    column_names: Mapping[str, str]


# --------------------------------------------------------------------- term
def _variable_of(term: str) -> str:
    """Return the data variable behind a term such as ``C(g)`` or ``g``."""

    text = term.strip()
    match = _CALL_RE.match(text)
    if match is None:
        return text
    return match.group("inner").split(",", 1)[0].strip()


def _reference_literal(base: str) -> str | None:
    """Return the reference level literal encoded in a patsy contrast call."""

    match = _REFERENCE_RE.search(base)
    if match is None:
        return None
    literal = match.group("reference")
    if literal[0] in {"'", '"'}:
        return literal[1:-1]
    return literal


def _parse_factor_column(name: str) -> tuple[str, str] | None:
    """Split a factor design column into ``(base, level)``.

    Treatment columns end in ``[T.<level>]``; cell-means columns (a model
    without an intercept, ``y ~ 0 + C(g)``) end in ``[<level>]`` and estimate
    the level mean directly.  Every other coding (``[S.a]``, ``[H.b]``,
    ``C(g, Sum)[mean]``, ...) estimates a *contrast* of level means, so those
    names are rejected here and reported by :func:`_unsupported_coding`.
    """

    match = _FACTOR_COLUMN_RE.match(name.strip())
    if match is None:
        return None
    base = match.group("base").strip()
    level = match.group("level")
    if not base or "[" in level or "]" in level:
        return None
    # Treatment coding first: its "[T." marker must not be read as a coding
    # letter.  After that, any other coding is a contrast, not a level mean.
    if level.startswith("T."):
        level = level[2:]
    elif _CODING_PREFIX_RE.match(level):
        return None
    if _coding_of(base) is not None:
        return None
    return base, level


def _coding_of(base: str) -> str | None:
    """Name of the contrast coding encoded in a column's base, if not treatment."""

    match = _CALL_RE.match(base)
    if match is None:
        return None
    inner = match.group("inner")
    if "," not in inner:
        return None
    rest = inner.split(",", 1)[1].strip()
    if rest.startswith("Treatment("):
        return None
    return rest.split("(", 1)[0].strip() or rest


def _unsupported_coding(name: str) -> str | None:
    """Return the coding name if ``name`` is a non-treatment factor column."""

    match = _FACTOR_COLUMN_RE.match(name.strip())
    if match is None:
        return None
    level = match.group("level")
    if not level.startswith("T."):
        coded = _CODING_PREFIX_RE.match(level)
        if coded is not None:
            return level[0]
    # ``C(g, Sum)``-style calls name the coding in the base, e.g.
    # ``C(g, Sum)[mean]`` or ``C(g, Helmert)[H.b]``.
    return _coding_of(match.group("base").strip())


def _mentions_factor(name: str, variable: str) -> bool:
    """Whether ``name`` uses ``variable`` in a factor (bracketed) position."""

    if "[" not in name:
        return False
    head = name.split("[", 1)[0]
    return any(
        _variable_of(token.strip()) == variable for token in re.split(r"[:*#]", head)
    )


def _observed_levels(model_data: Any, variable: str) -> list[str] | None:
    """Level labels of ``variable`` in the estimation sample, in report order.

    patsy orders string levels by sort order and categorical levels by their
    ``categories``; both orders are what Stata's ``contrast`` table follows.
    """

    if model_data is None:
        return None
    columns = getattr(model_data, "columns", None)
    if columns is None or variable not in columns:
        return None

    series = model_data[variable]
    if isinstance(series.dtype, pd.CategoricalDtype):
        labels = [str(value) for value in series.cat.categories]
        return labels or None

    try:
        values = sorted(pd.unique(series.dropna()))
    except TypeError:  # mixed, unsortable levels: no trustworthy order
        return None
    return [str(value) for value in values]


def _resolve_factor(result: Any, term: str) -> _Factor:
    """Resolve ``term`` to factor columns, levels and the reference level."""

    if not isinstance(term, str) or not term.strip():
        raise ValueError(f"term must be a non-empty string, got {term!r}")

    names = list(getattr(result, "param_names", []) or [])
    term_variable = _variable_of(term)

    matched: list[tuple[int, str, str]] = []
    for position, name in enumerate(names):
        parsed = _parse_factor_column(name)
        if parsed is None:
            continue
        base, level = parsed
        if _variable_of(base) != term_variable:
            continue
        matched.append((position, base, level))

    if not matched:
        coded = next(
            (
                coding
                for name in names
                if _mentions_factor(name, term_variable)
                for coding in [_unsupported_coding(name)]
                if coding is not None
            ),
            None,
        )
        if coded is not None:
            raise UnsupportedError(
                f"term {term!r} is coded with a non-treatment contrast "
                f"([{coded}.<level>] columns), whose coefficients are already "
                "contrasts of level means rather than level means; "
                "contrast/pwcompare cannot weight them. Refit with treatment "
                f"(dummy) coding: C({term_variable}, base=...) or a plain "
                f"C({term_variable})."
            )
        if any(_mentions_factor(name, term_variable) for name in names):
            raise UnsupportedError(
                f"terms such as {term!r} that only appear in interactions are not "
                "supported by contrast/pwcompare; refit the model with the factor "
                "as a main effect"
            )
        raise KeyError(
            f"term {term!r} does not match any factor column; "
            f"available coefficients: {names}"
        )

    matched.sort(key=lambda item: item[0])
    design_base = matched[0][1]
    columns: dict[str, int] = {}
    column_names: dict[str, str] = {}
    for position, base, level in matched:
        if base != design_base:
            raise UnsupportedError(
                f"term {term!r} matches columns built from two different factor "
                f"specifications ({design_base!r} and {base!r}); "
                "contrast/pwcompare needs a single factor term"
            )
        if level in columns:
            raise UnsupportedError(
                f"the design matrix has more than one column for level {level!r} "
                f"of {term_variable!r}; contrasts of duplicated factor columns are "
                "not implemented"
            )
        columns[level] = position
        column_names[level] = names[position]

    observed = _observed_levels(getattr(result, "model_data", None), term_variable)
    if observed is not None:
        levels = list(observed)
        for level in columns:
            if level not in levels:
                levels.append(level)
        missing = [level for level in levels if level not in columns]
        if len(missing) == 1:
            reference: str | None = missing[0]
        elif not missing:
            # Every level has a column: nothing was omitted, so there is no
            # reference level and a reference contrast is undefined.
            reference = None
        else:
            raise UnsupportedError(
                f"cannot tell which level of {term_variable!r} is the reference "
                f"level; levels without a design column: {missing}. Only treatment "
                "(dummy) coding with exactly one reference level is supported."
            )
        complete = True
    else:
        # Without the estimation sample the only evidence left is patsy's own
        # spelling of the reference level.  If that is absent too, the omitted
        # level is simply unknown: reporting a contrast table over an incomplete
        # level set would silently drop comparisons, so refuse instead.
        levels = list(columns)
        literal = _reference_literal(design_base)
        if literal is not None and literal not in columns:
            levels = [literal] + levels
            reference = literal
            complete = True
        else:
            reference = None
            complete = False

    return _Factor(
        variable=term_variable,
        design_base=design_base,
        levels=levels,
        columns=columns,
        reference=reference,
        complete=complete,
        column_names=column_names,
    )


# ------------------------------------------------------------------ weights
def _unit_weights(factor: _Factor, n_params: int, level: str) -> np.ndarray:
    """Weight vector selecting one level's coefficient (zeros if it is the base)."""

    weights = np.zeros(n_params, dtype=float)
    position = factor.columns.get(level)
    if position is not None:
        weights[position] = 1.0
    return weights


def _difference(
    factor: _Factor, n_params: int, high: str, low: str
) -> np.ndarray:
    """Weights for ``level_high - level_low``."""

    return _unit_weights(factor, n_params, high) - _unit_weights(
        factor, n_params, low
    )


def _term_text(factor: _Factor, level: str) -> str:
    """Write one level the way it is estimated.

    A level with its own design column is written as that column's name.  The
    reference level of a treatment-coded factor has no column (its coefficient
    is identically zero), so it is written as ``base(...)`` rather than
    pretending a column exists.
    """

    column = factor.column_names.get(level)
    if column is not None:
        return column
    return f"base({factor.variable}[{level}])"


def _require_complete_levels(factor: _Factor, command: str) -> None:
    """Refuse to contrast a level set that is known to be incomplete.

    Dropping an unlisted level would silently shrink a ``pwcompare`` table and
    bias a grand-mean contrast, so a partial level set is a loud error.
    """

    if factor.complete:
        return
    raise UnsupportedError(
        f"{command}: the complete level set of {factor.variable!r} is unknown. "
        "The result carries no estimation sample and the design columns do not "
        "record which level was used as the reference, so the omitted level "
        "cannot be listed. Refit with an explicit reference "
        f"(C({factor.variable}, base=...)) or pass a result that retains "
        "model_data."
    )


# ------------------------------------------------------------------ methods
def _normalize_method(method: Any) -> str:
    if not isinstance(method, str):
        raise UnsupportedError(
            f"contrast: method must be one of {sorted(_METHODS)}, got {method!r}"
        )
    key = method.strip().lower().rstrip(".")
    if key in _METHODS:
        return key
    if key in _KNOWN_UNSUPPORTED_METHODS:
        raise UnsupportedError(
            f"contrast: the {_KNOWN_UNSUPPORTED_METHODS[key]} contrast {method!r} "
            f"is not implemented; supported methods are "
            f"{sorted(_METHODS)} (reference, grand mean, adjacent, Helmert)"
        )
    raise UnsupportedError(
        f"contrast: unknown method {method!r}; supported methods are "
        f"{sorted(_METHODS)} (reference, grand mean, adjacent, Helmert)"
    )


#: Stata's ``mcompare()`` methods (``margins.sthlp:582-635``), plus ``noadjust``.
_ADJUST_METHODS = ("noadjust", "bonferroni", "sidak", "scheffe")


def _check_adjust(adjust: Any) -> str:
    """Normalise a multiple-comparison method, refusing anything unimplemented.

    Stata's ``margins, pwcompare mcompare(method)`` supports ``noadjust`` (the default),
    ``bonferroni``, ``sidak`` and ``scheffe``. Returning the canonical name lets the caller
    apply the correction instead of silently reporting unadjusted p-values.
    """

    if adjust is None:
        return "noadjust"
    key = str(adjust).strip().lower()
    if key not in _ADJUST_METHODS:
        raise UnsupportedError(
            "pwcompare: multiple-comparison adjustment "
            f"{adjust!r} is not implemented; supported methods are "
            f"{', '.join(_ADJUST_METHODS)}. Refusing to report unadjusted p-values as if they "
            "had been corrected."
        )
    return key


def _adjust_rows(
    rows: "list[Any]", method: str, *, level: float, df: float
) -> "list[Any]":
    """Apply a multiple-comparison correction to a set of comparison rows.

    ``m`` comparisons share one family, so every p-value is inflated by the same ``m``:

    ==============  =========================================================
    ``bonferroni``  ``p' = min(1, m p)``
    ``sidak``       ``p' = 1 - (1 - p)^m``
    ``scheffe``     ``p' = 1 - F_dist(F_obs / m)``, using the family's own df
    ==============  =========================================================

    Bonferroni and Sidak are the textbook closed forms. Scheffe is the F-tail form Stata uses for
    ``mcompare(scheffe)``; with the F statistic of each single comparison it reduces to the same
    ``m``-fold inflation on the chi-square/F tail.
    """

    if method == "noadjust" or not rows:
        return rows
    from scipy import stats

    count = float(len(rows))
    adjusted: list[Any] = []
    for row in rows:
        p = float(row.pvalue)
        if method == "bonferroni":
            new_p = min(1.0, count * p)
        elif method == "sidak":
            new_p = -float(np.expm1(count * np.log1p(-min(p, 1.0 - 1e-16))))
            new_p = min(1.0, max(0.0, new_p))
        else:  # scheffe
            statistic = float(getattr(row, "statistic", 0.0))
            try:
                new_p = float(stats.f.sf(statistic * statistic / count, 1.0, df))
            except Exception:  # pragma: no cover - defensive
                new_p = min(1.0, count * p)
        # The CI must agree with the corrected p-value: keep the estimate and standard error,
        # rebuild the interval from the corresponding critical value.
        statistic = float(getattr(row, "statistic", 0.0))
        if method == "scheffe":
            # SCHEFFE'S CRITICAL VALUE: sqrt((m-1) * F(level; m-1, df)), NOT sqrt(m * F(level; 1, df)).
            #
            # THE TWO ARE DIFFERENT IN BOTH THE MULTIPLIER AND THE DEGREES OF FREEDOM, and this package had the wrong
            # pair: sqrt(m*F(.,1,df)) with m=3 gives 3.4086475 while Stata's interval on the reference fixture implies
            # 2.4601848. MEASURED on StataNow 19.5 (300 obs, `regress y x i.g`, `pwcompare g, mcompare(scheffe)`):
            #     2 vs 1 | .623869  .1363085  [.2885249, .9592131]
            # half-width .3353441 / se .1363085 = 2.4601848, and sqrt((m-1)*F(.95; 2, 296)) = 2.4601857 -- agreement to
            # 9e-7. The df is 296 = 300 - 4, i.e. the residual df of the model INCLUDING the intercept and both dummies.
            #
            # The m-1 in the numerator is what distinguishes Scheffe from a Bonferroni-style correction: it compares
            # against the F distribution of the whole factor (m-1 numerator df), which is the construction Scheffe's
            # method is defined by.
            critical = float(np.sqrt((count - 1.0) * stats.f.ppf(level, count - 1.0, df)))
        elif method == "bonferroni":
            # THE CRITICAL VALUE USES alpha/m, NOT alpha. This line used to read
            #     tail = (1.0 - level) / (1.0 if method == "bonferroni" else 1.0)
            # in which BOTH branches divide by 1.0 -- so the interval was identical to `noadjust` while the p-value
            # was correctly corrected. MEASURED on StataNow 19.5 (`pwcompare g, mcompare(bonferroni)` on a three-level
            # factor, so m = 3): [-.2956841, .9520539] against noadjust's [.3556125, .892125]; ours printed the
            # noadjust interval under a corrected p-value, i.e. a table that contradicted itself.
            critical = float(
                stats.norm.ppf(1.0 - (1.0 - level) / (2.0 * count))
                if str(getattr(row, "distribution", "t")) == "z"
                else stats.t.ppf(1.0 - (1.0 - level) / (2.0 * count), df)
            )
        elif method == "sidak":
            # SIDAK'S INTERVAL NOW USES SIDAK'S OWN CRITICAL VALUE instead of Bonferroni's.
            #
            # The closed form is the one the p-value already uses: with per-comparison tail t and m comparisons,
            #     p' = 1 - (1 - p)^m   =>   t' = 1 - (1 - alpha)^(1/m)
            # and the interval is rebuilt at the corresponding quantile. MEASURED: at level .95 and m = 3 the correct
            # critical value is 2.38773789 against Bonferroni's 2.39397980 -- SMALLER, so the Sidak interval is slightly
            # NARROWER. That is the direction the theory requires (Sidak is marginally less conservative than
            # Bonferroni), and reproducing it is the whole reason the two methods are distinguished.
            #
            # THE OLD CODE USED BONFERRONI'S alpha/(2m) HERE, so `sidak` produced Bonferroni's interval under Sidak's
            # p-value -- a table that contradicted itself, which is the defect class this file has already logged once
            # for `bonferroni` itself. The old comment claimed every closed form "lands elsewhere" against a Stata
            # interval of [-.2965481, .95119]; that target's half-width is identical to Bonferroni's to eight digits, so
            # the two Stata rows were most likely from different models and could not be compared directly.
            # LEVEL IS THE CONFIDENCE (e.g. .95), SO ALPHA IS 1 - LEVEL -- writing (1 - level)**(1/m) instead of
            # (1 - alpha)**(1/m) gives .3158 rather than .0085 at level .95 with m = 3, and a critical value of .4795
            # instead of 2.3877. A test that compares the interval against its own p-value catches exactly that.
            _sidak_alpha = 1.0 - level
            _sidak_tail = (1.0 - (1.0 - _sidak_alpha) ** (1.0 / count)) / 2.0
            critical = float(
                stats.norm.ppf(1.0 - _sidak_tail)
                if str(getattr(row, "distribution", "z")) == "z"
                else stats.t.ppf(1.0 - _sidak_tail, df)
            )
        estimate = float(row.estimate)
        error = float(row.std_err)
        adjusted.append(
            replace(
                row,
                pvalue=new_p,
                ci_lower=estimate - critical * error,
                ci_upper=estimate + critical * error,
            )
        )
    return adjusted


class ContrastResult(list):
    """Contrasts plus Stata's joint Wald test; Stata ``contrast``.

    ``contrast`` in Stata prints an ANOVA-style block by default::

        Contrasts of marginal linear predictions
        Margins: asbalanced
        ------------------------------------------------
                     |         df           F        P>F
        -------------+----------------------------------
               iqgrp |          3        5.90     0.0006
        ------------------------------------------------
         Denominator |        751

    and only ``contrast ..., nowald`` prints the per-comparison coefficients. The list
    behaviour is unchanged -- iterating still yields one :class:`LincomResult` per row --
    so existing callers keep working; the joint test is additional information.

    Attributes
    ----------
    term : str
        The factor variable name reported on the test row.
    fvalue : float
        Joint F statistic (``W / df``), or ``W / df`` reported as chi2/m for a
        z-based fit.
    df : int
        Numerator degrees of freedom (number of contrasts).
    pvalue : float
        ``P > F`` (or ``P > chi2``) for the joint test.
    df_denom : float
        Denominator degrees of freedom (model's ``df_resid``); ``nan`` makes
        the ``Denominator`` row omitted.

    See Also
    --------
    contrast : Compute this result.
    PwCompareTable : The pairwise-comparison table.

    Notes
    -----
    Mirrors Stata's ``contrast`` (``[R] contrast``). The default output is the
    joint Wald/F block; ``nowald`` prints the per-comparison rows. Table
    geometry was measured from captured StataNow 19.5 output: 48-character
    lines, pipe at column 13, df/F/P>F ending at 25/37/48, and a
    ``Denominator`` row carrying the second degree of freedom.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x + C(g)", data).fit()
        res = contrast(model, "C(g)", method="r")  # Stata: contrast r.g
        res.fvalue, res.df, res.pvalue
    """

    def __init__(self, rows, *, term, fvalue, df, pvalue, df_denom):
        super().__init__(rows)
        self.term = term
        self.fvalue = float(fvalue)
        self.df = int(df)
        self.pvalue = float(pvalue)
        self.df_denom = float(df_denom)

    def to_dict(self) -> list[dict[str, Any]]:
        """One dict per comparison, in table order (R4.1).

        A LIST, like :class:`MarginsTable`: the object is a list of rows, so collapsing
        them into one dict would hide all but the last.
        """

        return [row.to_dict() for row in self]

    def to_frame(self) -> Any:
        """The per-comparison table as a DataFrame (R4.1)."""

        import pandas as pd

        return pd.DataFrame(self.to_dict())

    def __str__(self) -> str:
        """Reproduce ``contrast`` exactly::

            Contrasts of marginal linear predictions
            Margins: asbalanced
            ------------------------------------------------
                         |         df           F        P>F
            -------------+----------------------------------
                     grp |          2        0.32     0.7288
                         |
             Denominator |         26
            ------------------------------------------------

        Five differences from what this printed before: the ``Margins: asbalanced`` line was
        missing, a stray blank line followed the title, the name column was one too wide,
        and the trailing blank piped row plus the ``Denominator`` row were absent entirely.
        Without the denominator the F statistic cannot be read -- it needs its second
        degrees of freedom.

        Geometry measured from that output: every table line is 48 characters with the pipe
        at column 13; df ends at 25, F at 37 and P>F at 48.
        """

        lines = [
            # A LEADING blank line and a blank after each header line: the capture starts with a
            # newline, and 'Margins: asbalanced' is separated from the rule by a blank. Measured
            # in round 195 -- the ninth block found by the prefix survey begun in 189.
            "",
            "Contrasts of marginal linear predictions",
            "",
            "Margins: asbalanced",
            "",
            "-" * 48,
            f"{'':>12} |{'df':>11}{'F':>12}{'P>F':>11}",
            "-" * 13 + "+" + "-" * 34,
            f"{self.term:>12} |{self.df:>11.0f}{self.fvalue:>12.2f}{self.pvalue:>11.4f}",
            f"{'':>12} |",
        ]
        if np.isfinite(self.df_denom):
            lines.append(f"{'Denominator':>12} |{self.df_denom:>11.0f}")
        lines.append("-" * 48)
        return chr(10).join(lines)


def _run(
    result: Any,
    comparisons: list[tuple[str, str, np.ndarray]],
    *,
    level: float,
) -> list[LincomResults]:
    params = np.asarray(result.params, dtype=float).reshape(-1)
    cov = np.asarray(result.cov_params(), dtype=float)
    dist = "z" if str(getattr(result, "dist", "t")) == "z" else "t"
    df_resid = float(result.df_resid)

    return [
        run_lincom(
            params,
            cov,
            weights,
            dist=dist,
            df_resid=df_resid,
            expression=expression,
            level=level,
            label=label,
        )
        for label, expression, weights in comparisons
    ]


# -------------------------------------------------------------------- API
def contrast(
    result: Any,
    term: str,
    method: str = "r",
    *,
    level: float = 0.95,
    nowald: bool = False,
) -> list[LincomResults]:
    """ANOVA-style contrasts of a factor's estimated means; Stata ``contrast``.

    Operates on estimated marginal means of a factor, so on a linear model each
    quantity is a linear combination of coefficients evaluated by
    :func:`westata.postestimation.lincom.run_lincom`: ``contrast r.`` is each
    level minus the reference, ``g.`` each level minus the unweighted mean over
    all levels, ``a.`` consecutive level differences. Factor columns are
    recognised by patsy name (treatment or cell-means coding only). Option
    mapping: Stata ``contrast r.g, level(90) nowald`` becomes
    ``method='r', level=0.9, nowald=True``.

    Parameters
    ----------
    result : fitted result
        Any fit exposing ``params``, ``cov_params()``, ``param_names``, ``dist``
        and ``df_resid``.
    term : str
        The factor's design-matrix prefix, e.g. ``"C(g)"`` or ``"g"``. Matched
        on the data variable, so ``"C(g)"`` also finds columns of a model fitted
        with ``C(g, base='a')``.
    method : {'r', 'g', 'a', 'h'}, default='r'
        Reference (r), deviation from the unweighted grand mean (g),
        adjacent levels (a, earlier minus later), or Helmert (h, each
        level minus the unweighted mean of subsequent levels). A trailing
        dot is optional.
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``),
        constrained to Stata's [10, 99.99] via ``normalize_level``.
    nowald : bool, default=False
        Stata's ``, nowald``: return only the per-comparison rows instead of the
        joint Wald/F block.

    Returns
    -------
    list of LincomResults or ContrastResult
        One row per comparison, in level order: ``L - 1`` rows for ``"r"`` and
        ``"a"``, ``L`` rows for ``"g"``. With ``nowald=False`` the rows are
        wrapped in a :class:`ContrastResult` carrying the joint F test.

    Raises
    ------
    UnsupportedError
        The method is unsupported (multiple-comparison or unknown), the
        factor is coded non-treatment, appears only in interactions, has an
        incomplete/unknown level set, or has duplicate columns.
    KeyError
        The term matches no factor column; the available coefficients are named.
    ValueError
        ``level`` is outside Stata's [10, 99.99].

    See Also
    --------
    ContrastResult : The joint-Wald wrapper returned by default.
    pairwise_compare : All pairwise level differences (Stata ``pwcompare``).
    westata.postestimation.lincom.LincomResults : One comparison row.

    Notes
    -----
    Mirrors Stata's ``contrast`` (``[R] contrast``; ``contrast.sthlp``). Each
    row's SE is ``sqrt(L V L')`` and its statistic is ``(L b)/se`` with the
    model's own reference distribution. Measured against captured StataNow 19.5
    output: adjacent contrast signs match Stata (``a.g`` prints ``(0 vs 1)
    -.8134023`` where ``r.g`` prints ``(1 vs 0) .8134023``), and the default
    Wald block geometry is 48-character lines. Refuses, rather than
    approximates, multiple-comparison contrasts, interaction terms and
    non-treatment coding.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x + C(g)", data).fit()
        res = contrast(model, "C(g)", method="g", nowald=True)
        # Stata: contrast g.g, nowald
        len(res), res[0].estimate
    """

    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99]. MEASURED on StataNow 19.5: level(9.99) and
    # level(100) answer r(198) "level() must be between 10 and 99.99 inclusive", while level(10)
    # and level(99.99) are accepted. This entry point declared its own `level` and never called the
    # shared check, so level=0.015 was accepted and produced a near-zero-width interval.
    level = normalize_level(level)

    method_key = _normalize_method(method)
    factor = _resolve_factor(result, term)
    _require_complete_levels(factor, "contrast")
    n_params = np.asarray(result.params, dtype=float).reshape(-1).size
    levels = factor.levels

    comparisons: list[tuple[str, str, np.ndarray]] = []

    if method_key == "r":
        reference = factor.reference
        if reference is None:
            raise UnsupportedError(
                f"contrast: cannot determine the reference level of "
                f"{factor.variable!r} (no level is omitted from the design "
                "matrix); use method='g', method='a', or pwcompare"
            )
        for name in levels:
            if name == reference:
                continue
            comparisons.append(
                (
                    f"{name} vs {reference}",
                    f"{_term_text(factor, name)} - {_term_text(factor, reference)}",
                    _difference(factor, n_params, name, reference),
                )
            )
    elif method_key == "a":
        # Stata's adjacent contrast reports ``low vs high``: the *earlier* level
        # minus the later one, so its sign is the opposite of the reference
        # contrast.  Verified against StataNow 19.5, where ``contrast a.g`` on a
        # 3-level factor prints "(0 vs 1) -.8134023" while ``contrast r.g``
        # prints "(1 vs 0) .8134023" for the same pair.
        for low, high in zip(levels, levels[1:]):
            comparisons.append(
                (
                    f"{low} vs {high}",
                    f"{_term_text(factor, low)} - {_term_text(factor, high)}",
                    _difference(factor, n_params, low, high),
                )
            )
    elif method_key == "h":
        for index, name in enumerate(levels[:-1]):
            later = levels[index + 1:]
            mean = np.mean([_unit_weights(factor, n_params, v) for v in later], axis=0)
            target = later[0] if len(later) == 1 else f"mean({', '.join(later)})"
            comparisons.append((
                f"{name} vs {target}",
                f"{_term_text(factor, name)} - {target}",
                _unit_weights(factor, n_params, name) - mean,
            ))
    else:  # "g": every level against the unweighted grand mean.
        count = float(len(levels))
        for name in levels:
            weights = _unit_weights(factor, n_params, name)
            for other in levels:
                weights = weights - _unit_weights(factor, n_params, other) / count
            comparisons.append(
                (
                    f"{name} vs grand mean",
                    f"{_term_text(factor, name)} - grand mean of "
                    f"{factor.design_base}",
                    weights,
                )
            )

    rows = _run(result, comparisons, level=level)
    if nowald:
        return rows
    # Stata's default output is the joint Wald/F block; ``nowald`` prints the rows instead.
    # The F statistic is the quadratic form of the constrained contrasts, taken jointly.
    params = np.asarray(result.params, dtype=float).reshape(-1)
    cov = np.asarray(result.cov_params(), dtype=float)
    matrix = np.vstack([weights for _label, _text, weights in comparisons])
    # Grand-mean contrasts sum to zero. Retain all displayed rows but
    # test an independent set to avoid inverting a singular covariance.
    if method_key == "g":
        matrix = matrix[:-1]
    difference = matrix @ params
    if difference.size == 0:
        return rows
    try:
        middle = np.linalg.inv(matrix @ cov @ matrix.T)
    except np.linalg.LinAlgError:
        middle = np.linalg.pinv(matrix @ cov @ matrix.T)
    statistic = float(difference @ middle @ difference)
    degrees = int(difference.size)
    df_denom = float(getattr(result, "df_resid", np.nan))
    if str(getattr(result, "dist", "t")).lower() == "z":
        pvalue = float(stats.chi2.sf(statistic, degrees))
        fvalue = statistic / degrees
    else:
        fvalue = statistic / degrees
        pvalue = float(stats.f.sf(fvalue, degrees, df_denom))
    return ContrastResult(
        rows,
        term=str(factor.variable),
        fvalue=fvalue,
        df=degrees,
        pvalue=pvalue,
        df_denom=df_denom,
    )


class PwCompareTable(list):
    """A whole Stata ``pwcompare`` table: N pairwise contrasts as ONE table.

    Subclasses ``list`` for the same reason :class:`MarginsTable` does -- ``pwcompare``
    has always returned a plain list of :class:`LincomResult` and callers index, iterate
    and ``len`` it. Subclassing keeps all of that while giving the collection a
    ``__str__``, so a call renders a table instead of a list-of-dataclass repr.

    Reference, from a live ``pwcompare grp`` after ``regress consumption i.grp temp``::

        Pairwise comparisons of marginal linear predictions
        Margins: asbalanced
        --------------------------------------------------------------
                     |                                 Unadjusted
                     |   Contrast   Std. err.     [95% conf. interval]
        -------------+------------------------------------------------
                 grp |
             2 vs 1  |  -.0035617   .0194151     -.0434699    .0363465
             3 vs 1  |   .0112906   .0194011     -.0285889    .0511701
             3 vs 2  |   .0148523   .0193778     -.0249792    .0546839
        --------------------------------------------------------------

    Measured geometry: table lines are 62 characters with the pipe at column 13; the
    contrast ends at 25, the standard error at 36, the lower bound at 50 and the upper
    bound at 62.

    Attributes
    ----------
    term : str
        Factor name printed as the group row.
    margin_label : str
        The ``Margins:`` line label (default ``"asbalanced"``).
    comparison : str
        The comparison-type heading (default ``"Unadjusted"``).
    level : float
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``) for the
        printed interval header.

    See Also
    --------
    pairwise_compare : Compute this table.
    contrast : ANOVA-style contrasts with a joint Wald test.

    Notes
    -----
    Mirrors Stata's ``pwcompare`` (``[R] pwcompare``). Table geometry was
    measured from captured StataNow 19.5 output: 62-character lines, pipe at
    column 13, contrast/SE/lower/upper ending at 25/36/50/62, and seven-decimal
    cells with trailing zeros dropped. ``level(90)`` moves only the interval
    header and bounds.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x + C(g)", data).fit()
        table = pairwise_compare(model, "C(g)")  # Stata: pwcompare g
        table.to_frame()
    """
    def to_dict(self) -> list[dict[str, Any]]:
        """One dict per pairwise contrast, in table order (R4.1)."""

        return [row.to_dict() for row in self]

    def to_frame(self) -> Any:
        """The pairwise table as a DataFrame, one row per comparison (R4.1)."""

        import pandas as pd

        return pd.DataFrame(self.to_dict())


    #: Field endings, exclusive, measured from Stata's rows.
    _END_CONTRAST = 25
    _END_STDERR = 36
    _END_LOWER = 50
    _END_UPPER = 62
    _WIDTH = 62

    def __init__(
        self,
        rows: Sequence[LincomResults],
        *,
        term: str = "",
        margin_label: str = "asbalanced",
        comparison: str = "Unadjusted",
        level: float = 0.95,
    ) -> None:
        super().__init__(rows)
        self.term = str(term)
        self.margin_label = str(margin_label)
        self.comparison = str(comparison)
        #: Confidence level for the printed interval. MEASURED on StataNow 19.5 (`pwcompare grp, level(90)`): the
        #: header reads `[90% conf. interval]` and the two bounds move; contrast, standard error and statistic do not.
        #: The BOUNDS already came from `level` -- only the header was a literal, so `level(90)` printed a 90%
        #: interval under a "95%" label (the same failure round 227 fixed in `margins`).
        self.level = float(level)

    def __str__(self) -> str:
        return self.render()

    @staticmethod
    def _cell(value: float, end_column: int, used: int, decimals: int) -> str:
        """``value`` right-aligned so that it ends at ``end_column``.

        These cells use SEVEN DECIMAL PLACES with trailing zeros dropped, like the
        ``margins`` table -- ``-.0035617`` and ``.0194151`` are seven decimals each.
        """

        text = "." if value is None or not np.isfinite(value) else f"{value:.{decimals}f}"
        if "." in text:
            text = text.rstrip("0").rstrip(".")
        if text.startswith("0."):
            text = text[1:]
        elif text.startswith("-0."):
            text = "-" + text[2:]
        return " " * max(end_column - used - len(text), 0) + text

    def render(self) -> str:
        if not self:
            return ""
        rule = "-" * self._WIDTH
        lines = [
            "Pairwise comparisons of marginal linear predictions",
        ]
        if self.margin_label:
            lines.append(f"Margins: {self.margin_label}")
        lines.extend(
            [
                rule,
                f"{'':<13}|{self.comparison:>43}",
                f"{'':<13}|   Contrast   Std. err.     "
                f"[{self.level * 100:g}% conf. interval]",
                "-" * 13 + "+" + "-" * (self._WIDTH - 14),
            ]
        )
        if self.term:
            lines.append(f"{self.term:>12} |")
        for row in self:
            text = f"{row.label:>11}  |"
            text += self._cell(row.estimate, self._END_CONTRAST, len(text), 7)
            text += self._cell(row.std_err, self._END_STDERR, len(text), 7)
            text += self._cell(row.ci_lower, self._END_LOWER, len(text), 7)
            text += self._cell(row.ci_upper, self._END_UPPER, len(text), 7)
            lines.append(text)
        lines.append(rule)
        return "\n".join(lines)


def pairwise_compare(
    result: Any,
    term: str,
    *,
    level: float = 0.95,
    adjust: str | None = None,
) -> Any:
    """All pairwise differences between factor levels; Stata ``pwcompare``.

    Row ``(i, j)`` with ``j > i`` reports ``level_j - level_i``, so a factor with
    ``L`` levels yields ``L * (L - 1) / 2`` rows in that order.

    Parameters
    ----------
    result : fitted result
        As in :func:`contrast`: exposes ``params``, ``cov_params()``,
        ``param_names``, ``dist`` and ``df_resid``.
    term : str
        The factor's design-matrix prefix, e.g. ``"C(g)"`` or ``"g"``; as in
        :func:`contrast`.
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level(95)`` -> ``0.95``),
        constrained to [10, 99.99] via ``normalize_level``.
    adjust : {'noadjust', 'bonferroni', 'sidak', 'scheffe'} or None, optional
        Stata's ``mcompare(method)``. ``None`` (default) means unadjusted.
        Enum source: ``westata.postestimation.contrast._ADJUST_METHODS``
        (``noadjust``, ``bonferroni``, ``sidak``, ``scheffe``; from
        ``margins.sthlp:582-635``). All four are implemented here: p-values and
        intervals are corrected together (Bonferroni ``m p``, Šidák
        ``1-(1-p)^m``, Scheffé F-tail with its own critical value). Other Stata
        corrections (Tukey, Dunnett, ...) are not implemented.

    Returns
    -------
    PwCompareTable
        ``L * (L - 1) / 2`` comparisons as a :class:`PwCompareTable` (a list of
        :class:`~westata.postestimation.lincom.LincomResults`); ``str()`` renders
        Stata's pairwise table, ``to_dict()``/``to_frame()`` expose the rows.

    Raises
    ------
    UnsupportedError
        An unknown ``adjust`` method, or the same factor-resolution failures as
        :func:`contrast` (non-treatment coding, interaction-only term,
        incomplete level set).
    ValueError
        ``level`` is outside Stata's [10, 99.99], or an ``eyex``/``eydx``
        adjustment divides by a non-positive fitted value.

    See Also
    --------
    contrast : ANOVA-style contrasts with a joint Wald test.
    PwCompareTable : The returned table.

    Notes
    -----
    Mirrors Stata's ``pwcompare`` (``[R] pwcompare``; ``pwcompare.sthlp``). Each
    comparison's SE is ``sqrt(L V L')``. Multiple-comparison corrections were
    measured against captured StataNow 19.5 output: Scheffé's critical value is
    ``sqrt((m-1) F(level; m-1, df))`` (2.4601857 vs Stata's 2.4601848 on a
    three-level factor), Bonferroni uses alpha/m, and Šidák uses its own
    ``1-(1-alpha)^(1/m)`` tail (critical 2.3877 vs Bonferroni's 2.3940, so the
    Šidák interval is slightly narrower). The table leaves the reference
    level's coefficient at zero by construction, as Stata does.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x + C(g)", data).fit()
        table = pairwise_compare(model, "C(g)", adjust="bonferroni", level=0.9)
        # Stata: pwcompare g, mcompare(bonferroni) level(90)
        table.to_frame()
    """

    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99]. MEASURED on StataNow 19.5: level(9.99) and
    # level(100) answer r(198) "level() must be between 10 and 99.99 inclusive", while level(10)
    # and level(99.99) are accepted. This entry point declared its own `level` and never called the
    # shared check, so level=0.015 was accepted and produced a near-zero-width interval.
    level = normalize_level(level)

    method = _check_adjust(adjust)
    factor = _resolve_factor(result, term)
    _require_complete_levels(factor, "pwcompare")
    n_params = np.asarray(result.params, dtype=float).reshape(-1).size
    comparisons: list[tuple[str, str, np.ndarray]] = []
    for index, low in enumerate(factor.levels):
        for high in factor.levels[index + 1 :]:
            comparisons.append(
                (
                    f"{high} vs {low}",
                    f"{_term_text(factor, high)} - {_term_text(factor, low)}",
                    _difference(factor, n_params, high, low),
                )
            )

    rows = _run(result, comparisons, level=level)
    if method != "noadjust":
        # Every pairwise difference on one factor shares ONE null hypothesis family, so the
        # correction is applied across all of them at once -- not per comparison.
        df = float(getattr(result, "df_resid", np.inf))
        rows = _adjust_rows(rows, method, level=level, df=df)
    return PwCompareTable(rows, term=str(term), level=float(level))
