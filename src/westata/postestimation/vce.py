"""Variance-covariance reporting: Stata's ``estat vce``.

Stata prints the coefficient covariance matrix (and, with ``, correlation``, the
corresponding correlation matrix) after any estimation command.  westata always
*held* the matrix on the result object -- :meth:`StataResults.cov_params` -- but
had no way to render it, so a user who wanted Stata's ``estat vce`` output had to
reach into the matrix themselves and format it.

The two commands differ only in what is printed:

``estat vce``
    The covariance matrix ``V`` itself.
``estat vce, correlation``
    The correlation matrix ``D^-1/2 V D^-1/2`` where ``D = diag(V)``, i.e. each
    entry divided by the two standard errors.  Stata prints zeros on the
    diagonal of this matrix (a variable is not "correlated with itself" in the
    output), which is why the diagonal is blanked below.

Both matrices are symmetric and Stata prints the lower triangle only.
"""

from __future__ import annotations

from typing import Any, Sequence

from westata.postestimation.names import stata_display_name
from westata.errors import ConsistencyError, UnsupportedError

import numpy as np
import pandas as pd

__all__ = ["VceMatrix", "estat_vce"]


def _stata_order_of(result: Any, size: int) -> list[int]:
    """Stata's parameter order, or the identity when it is unavailable.

    ``_stata_order`` also refuses on ambiguous factor terms; the identity then keeps
    the matrix internally consistent even though it will not match Stata's ordering.
    """

    try:
        order = list(result._stata_order())
    except (AttributeError, NotImplementedError):
        return list(range(size))
    if len(order) != size:
        return list(range(size))
    return order


def _display_name(name: str) -> str:
    """Deprecated shim: the mapping lives in :mod:`westata.postestimation.names`.

    Kept as a thin wrapper so existing imports keep working; the behaviour is that one
    implementation's, which is the point -- a second copy would drift.
    """

    return stata_display_name(name)


def _format_entry(value: float, width: int) -> str:
    """Stata's ``%9.0g`` cell: no leading zero, at most NINE characters of number.

    Derived in round 165 by putting each raw covariance beside Stata's printed text for the whole
    matrix at once, after four attempts at a ``%.Ng`` loop had failed. Two branches decide the
    rendering:

        decimal exponent >= -5  ->  FIXED POINT, as many decimals as fit in nine characters
        decimal exponent <= -6  ->  SCIENTIFIC, as many mantissa digits as fit in nine

    which is exactly the threshold the reference matrix straddles:

        3.5445e-05   (exp -5)  ->  .00003545      fixed, 8 signif figs
        9.1409e-06   (exp -6)  ->  9.141e-06      scientific
        -1.158e-05   (exp -5)  ->  -.00001158     fixed
        -3.106e-07   (exp -7)  ->  -3.106e-07     scientific
        .00720832    (exp -3)  ->  .00720832      fixed

    ``%.Ng`` cannot produce this: it switches to scientific at e-05, so ``.00003545`` came out as
    ``3.5445e-05``. The leading zero is dropped in the fixed branch and the exponent is written
    without a leading zero either (``e-06``, not ``e-007``).
    """

    if value is None or not np.isfinite(value):
        return f"{'.':>{width}}"
    number = float(value)
    if number == 0.0:
        return "0".rjust(width)

    from decimal import Decimal, ROUND_HALF_UP

    magnitude = abs(Decimal(repr(number)))
    exponent = magnitude.adjusted()
    budget = 9
    text = ""
    if exponent >= -5:
        # Fixed point: take the most decimals that still fit.
        for places in range(15, -1, -1):
            candidate = format(
                magnitude.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP), "f"
            )
            if "." in candidate:
                candidate = candidate.rstrip("0").rstrip(".")
            if candidate.startswith("0."):
                candidate = candidate[1:]
            if len(candidate) <= budget:
                text = candidate
                break
    else:
        # Scientific: most mantissa digits that still fit beside the exponent.
        for digits in range(9, 0, -1):
            mantissa = (magnitude.scaleb(-exponent)).quantize(
                Decimal(1).scaleb(-(digits - 1)), rounding=ROUND_HALF_UP
            )
            body = format(mantissa, "f")
            if "." in body:
                body = body.rstrip("0").rstrip(".")
            sign = "-" if exponent < 0 else "+"
            candidate = f"{body}e{sign}{abs(exponent):02d}"
            if len(candidate) <= budget:
                text = candidate
                break
    if not text:  # pragma: no cover - only reachable for absurd magnitudes
        text = f"{number:.1g}"
    if number < 0:
        text = "-" + text
    return text.rjust(width)


class VceMatrix:
    """A printed variance-covariance (or correlation) matrix.

    Returned by :func:`estat_vce`. Stata prints the lower triangle; ``values``
    holds the full symmetric matrix.

    Attributes
    ----------
    names : list of str
        Row/column labels in Stata's spelling.
    values : pandas.DataFrame
        Full symmetric matrix indexed and columned by ``names``; the
        machine-readable surface. ``str()``/``render()`` print the lower triangle.
    kind : {'covariance', 'correlation'}
        Which matrix is held (no named constant; data field). Enum source: n/a
        (value domain inline; this is a plain string field set by
        :func:`estat_vce` from its ``correlation`` option).
    model_label : str
        Estimator name used in the printed title; empty when not supplied.
    response_label : str
        Dependent-variable name heading the column block for discrete models;
        empty otherwise.
    group : {'', 'block', 'diag'}
        Stata's ``estat vce, block``/``, diag`` grouping: ``'block'`` prints
        every equation panel including cross blocks, ``'diag'`` only the
        same-equation panels, ``''`` the ungrouped table.

    See Also
    --------
    estat_vce : Compute this result.

    Notes
    -----
    Corresponds to Stata's ``estat vce`` (and ``, correlation``/``, block``/
    ``, diag``). Cell formatting (``%9.0g``) and the table layout were measured
    against StataNow 19.5; correlation matrices blank the diagonal to zero as
    Stata does.

    Examples
    --------
    Pseudocode (not executed)::

        mat = estat_vce(model)                       # Stata: estat vce
        corr = estat_vce(model, correlation=True)    # Stata: estat vce, correlation
        str(mat), corr.to_frame()
    """

    __slots__ = ("names", "values", "kind", "model_label", "response_label", "group")

    def __init__(
        self,
        names: Sequence[str],
        values: np.ndarray,
        kind: str,
        model_label: str = "",
        response_label: str = "",
        group: str = "",
    ) -> None:
        #: Estimator name for the title ("Covariance matrix of coefficients of logit
        #: model") and the dependent-variable name heading the column block. Both come
        #: from the fit; empty when the caller did not supply them.
        self.model_label = str(model_label)
        self.response_label = str(response_label)
        labels = list(names)
        matrix = np.asarray(values, dtype=float)
        if matrix.shape != (len(labels), len(labels)):
            raise ValueError(
                f"matrix must be {len(labels)}x{len(labels)}, got {matrix.shape}"
            )
        self.names = labels
        self.values = pd.DataFrame(matrix, index=labels, columns=labels)
        self.kind = kind
        #: ``""``, ``"block"`` or ``"diag"`` -- Stata's ``estat vce, block|diag`` print the matrix one
        #: EQUATION at a time with a caption per panel. MEASURED on StataNow 19.5 after
        #: ``sureg (y1 x1 x2) (y2 x1 x2)``::
        #:
        #:     estat vce, block                    estat vce, diag
        #:     "Covariances of equation y1"        "covariance matrix of equation y1"
        #:     "Covariances of equation y2          "covariance matrix of equation y2"
        #:      (row) by equation y1 (column)"
        #:     "Covariances of equation y2"
        #:
        #: So `block` shows EVERY panel including the cross blocks, while `diag` keeps only the
        #: same-equation panels. The capitalisation differs too, which is why the two captions are
        #: separate strings rather than one format with a flag.
        self.group = str(group)

    # -- presentation ---------------------------------------------------
    def __str__(self) -> str:
        return self.render()

    def __repr__(self) -> str:
        return (
            f"<VceMatrix {self.kind}: {len(self.names)} parameters>"
        )

    def to_frame(self) -> pd.DataFrame:
        """Return the full symmetric matrix."""

        return self.values

    def render(self, *, width: int | None = None) -> str:
        """Render the lower triangle the way Stata prints it."""

        if self.group:
            return self._render_grouped(width=width)
        labels = self.names
        name_width = max([8, *(len(label) for label in labels)]) + 2
        # Stata sizes each numeric column to fit the widest entry *and* the
        # column heading, so long parameter names do not collide with their
        # neighbour's heading.
        matrix = self.values.to_numpy()
        cell_width = max(
            [10, *(len(_format_entry(v, 1)) + 2 for v in matrix.ravel() if v == v)]
        )
        if width is None:
            width = max(
                cell_width,
                *(len(label) + 2 for label in labels),
            )

        header = " " * name_width + "".join(
            f"{label:>{width}}" for label in labels
        )

        # Stata's layout, measured from a live ``estat vce`` after ``logit y x1 x2``::
        #
        #     Covariance matrix of coefficients of logit model
        #                  | y
        #             e(V) |         x1          x2       _cons
        #     -------------+-----------------------------------
        #     y            |
        #               x1 |   .0168817
        #               x2 | -.00338524   .01251233
        #            _cons |  .00121321  -.00025332   .01065644
        #
        # Three pieces were missing entirely: the title names the MODEL, the column
        # block is headed by the dependent variable on its own line, and the row labels
        # sit under an "e(V)" caption. Without them the matrix is present but a reader
        # cannot tell which model or equation it belongs to.
        model = self.model_label.strip()
        title = (
            f"Covariance matrix of coefficients of {model} model"
            if model and self.kind == "covariance"
            else (
                "Covariance matrix"
                if self.kind == "covariance"
                else "Correlation matrix of coefficients"
            )
        )
        lead = 12  # "        e(V) " puts the pipe at column 13
        # Stata's eleven-line-free block is exactly this, measured in round 165:
        #   ''                                       blank
        #   'Covariance matrix of coefficients ...'  title
        #   ''                                       blank
        #   '        e(V) |          s  ...'         62 wide
        #   '-------------+---------------...'       61 wide (ONE shorter than the rows)
        #   '           s |  .00003545    ...'       62 wide, blank after the diagonal
        # Note there is NO "<response> |" row: the dependent variable appears only in the column
        # heading. An earlier version printed one and shifted every line down by one.
        # The row width scales with the number of columns: 13 (label block) + 12 per cell + 1
        # trailing space. Measured on two matrices: three regressors -> 50, four -> 62. A fixed 62
        # made every narrower table over-padded.
        padding = 12
        row_width = lead + 1 + padding * len(labels) + 1
        lines = ["", title, ""]
        # The response-variable lines exist ONLY for the discrete models. Measured in round 165:
        #   regress -> 9 lines, no "| lnw" header line and no "lnw |" row
        #   logit   -> 11 lines, BOTH present ("             | hi" then "hi           |")
        # Treating them as universal is what made the OLS table one line too long.
        discrete = model in {"logit", "probit", "cloglog", "logistic"}
        if discrete and self.response_label:
            # 61 wide, matching the separator rather than the 62-wide numeric rows.
            lines.append(f"{'':>{lead}} | {self.response_label}".ljust(row_width - 1))
        # Each cell is TWELVE characters: the value right-aligned in 11 then one space.
        # Splitting Stata's own rows into 12-character slices reproduces them exactly:
        #   '  .00121321 ' | ' -.00025332 ' | '  .01065644'
        lines.append(
            (f"{'e(V)':>{lead}} |" + " ".join(f"{label:>11}" for label in labels)).ljust(
                row_width
            )
        )
        # The separator is 61 characters -- ONE SHORTER than the 62-wide rows, which is what
        # Stata prints.
        lines.append("-" * (lead + 1) + "+" + "-" * (row_width - lead - 3))
        if discrete and self.response_label:
            # The discrete models repeat the response as a row label above the coefficients.
            # This line is 61 wide, like the separator -- not the 62 of the numeric rows.
            lines.append(f"{self.response_label:<{lead}} |".ljust(row_width - 1))
        for row, label in enumerate(labels):
            # Every row is padded to 62 characters, blank after the diagonal -- measured from
            # Stata, which prints '       _cons | -.00049044  ...  .00720832 ' with the trailing
            # space that makes the width 62.
            cells = " ".join(
                _format_entry(matrix[row, col], 11)
                for col in range(row + 1)
            )
            lines.append((f"{label:>{lead}} |" + cells).ljust(row_width))
        # No trailing blank line: Stata's block ends on the last coefficient row.
        return chr(10).join(lines)


    def _render_grouped(self, *, width: int | None = None) -> str:
        """``estat vce, block`` / ``estat vce, diag``: one panel per equation pair.

        MEASURED on StataNow 19.5 after ``sureg (y1 x1 x2) (y2 x1 x2)``. ``block`` prints three panels --
        y1, y2-by-y1, y2 -- and ``diag`` prints only the two same-equation ones. Each panel repeats the
        column header and separator, and the captions differ in case between the two options.
        """

        labels = self.names
        equations: list[str] = []
        for label in labels:
            name = _equation_of(label)
            if name not in equations:
                equations.append(name)
        # Terms within one equation, in the order they appear.
        terms: dict[str, list[int]] = {equation: [] for equation in equations}
        for index, label in enumerate(labels):
            terms[_equation_of(label)].append(index)
        # Only strip the equation prefix when there is more than one equation, matching the
        # single-equation table which prints bare names.
        multi = len(equations) > 1

        def short(index: int) -> str:
            label = labels[index]
            if not multi:
                return label
            for separator in (":", "#"):
                if separator in label:
                    return label.split(separator, 1)[1]
            return label

        blocks: list[str] = ["", self._title(), ""]
        for row_equation in equations:
            row_terms = terms[row_equation]
            for column_equation in equations:
                if self.group == "diag" and column_equation != row_equation:
                    continue
                if self.group == "block" and equations.index(column_equation) > equations.index(
                    row_equation
                ):
                    continue
                if row_equation == column_equation:
                    caption = (
                        f"  Covariances of equation {row_equation}"
                        if self.group == "block" and multi
                        else f"  covariance matrix of equation {row_equation}"
                    )
                else:
                    caption = (
                        f"  Covariances of equation {row_equation} (row) by equation "
                        f"{column_equation} (column)"
                    )
                column_terms = terms[column_equation]
                blocks.append(caption)
                blocks.append("")
                name_width = max([8, *(len(short(i)) for i in row_terms)]) + 2
                cell_width = max(
                    10,
                    *(
                        len(_format_entry(self.values.to_numpy()[r, c], 1)) + 2
                        for r in row_terms
                        for c in column_terms
                        if r >= c
                    ),
                )
                panel_width = max(cell_width, *(len(short(i)) + 2 for i in row_terms))
                header = " " * name_width + "".join(
                    f"{short(i):>{panel_width}}" for i in column_terms
                )
                blocks.append((f"{'':>{12}} |" + header).ljust(13 + 1 + 12 * len(column_terms) + 1))
                blocks.append("-" * 13 + "+" + "-" * (12 * len(column_terms) + 1))
                matrix = self.values.to_numpy()
                for row in row_terms:
                    cells = " ".join(
                        _format_entry(matrix[row, column], 11)
                        for column in column_terms
                        if column <= row
                    )
                    blocks.append((f"{short(row):>{12}} |" + cells).ljust(
                        13 + 1 + 12 * len(column_terms) + 1
                    ))
                blocks.append("")
        return chr(10).join(blocks).rstrip(chr(10))

    def _title(self) -> str:
        model = self.model_label.strip()
        if self.kind == "covariance":
            return (
                f"Covariance matrix of coefficients of {model} model"
                if model
                else "Covariance matrix"
            )
        return "Correlation matrix of coefficients"


def _equation_of(name: str) -> str:
    """The equation part of a Stata parameter name (``y1:x1`` -> ``y1``).

    Stata prints multi-equation coefficients as ``<equation>:<term>``; a single-equation model has no
    colon at all and is treated as one unnamed equation.
    """

    # TWO SEPARATORS APPEAR IN PRACTICE: Stata's own `e(b)` names use `:` (`y1:x1`), while this
    # package's printed table renders them as `y1#x1`. Both must be understood.
    text = str(name)
    for separator in (":", "#"):
        if separator in text:
            return text.split(separator, 1)[0]
    return ""


def _parse_equation_spec(spec: Any) -> "tuple[list[str] | None, list[str] | None]":
    """Stata's ``equation(spec)``: one equation list, or ``rows \\ cols``.

    ``estat_vce.sthlp:82-87``: "If ``spec`` is ``eqlist``, the VCE for the listed equations is
    displayed.  If ``spec`` is ``eqlist1 \\ eqlist2`` ... the submatrix for the equations in
    ``eqlist1`` (rowwise) and ``eqlist2`` (columnwise) is displayed.  If ``spec`` is ``*``, all
    equations are displayed."  An empty result means "all".
    """

    if spec is None:
        return None, None
    if isinstance(spec, str) and spec.strip() == "*":
        return [], []
    if isinstance(spec, str):
        parts = [part.strip() for part in spec.split("\\")]
        if len(parts) == 2:
            rows = [name for name in parts[0].split() if name]
            columns = [name for name in parts[1].split() if name]
            return rows, columns
        listed = [name for name in spec.split() if name]
        return listed, listed
    listed = [str(name) for name in spec]
    return listed, listed


def estat_vce(
    result: Any,
    *,
    correlation: bool = False,
    equation: Any = None,
    block: bool = False,
    diag: bool = False,
    format: str | None = None,
) -> VceMatrix:
    """Stata's ``estat vce`` / ``estat vce, correlation``.

    Renders the coefficient covariance matrix ``V`` (or the correlation matrix
    ``D^-1/2 V D^-1/2``) in Stata's lower-triangle layout. Stata's options map
    as ``, correlation`` -> ``correlation=True``, ``, equation()`` ->
    ``equation=``, ``, block``/``, diag`` -> ``block=``/``diag=``.

    Parameters
    ----------
    result : fitted result
        Any fitted westata result exposing ``param_names`` and
        ``cov_params()``.
    correlation : bool, default=False
        When true, print the coefficient correlation matrix instead of the
        covariance matrix.  The diagonal is blanked to ``0`` exactly as Stata
        does.
    equation : str or sequence or None, optional
        Stata's ``equation()``: an equation list, ``"eqlist1 \\ eqlist2"`` for a
        row/column submatrix, or ``"*"`` for all equations. Selects a
        submatrix; never recomputes it. A non-square row/column split is
        refused.
    block : bool, default=False
        Print the matrix grouped into equation panels including cross blocks
        (Stata's ``, block``).
    diag : bool, default=False
        Print only the same-equation panels (Stata's ``, diag``); takes
        precedence over ``block``.
    format : str or None, optional
        Accepted for Stata-option compatibility; the cell format is fixed to
        Stata's ``%9.0g`` rendering.

    Returns
    -------
    VceMatrix
        ``names``, ``values`` (full DataFrame), ``kind`` and ``group``;
        ``str(...)``/``render()`` give the printed lower triangle and
        ``to_frame()`` the full symmetric matrix.

    Raises
    ------
    TypeError
        When the result exposes neither ``param_names`` nor
        ``stata_param_names``.
    ConsistencyError
        When ``equation()`` names an unknown equation or selects no
        coefficients.
    UnsupportedError
        For a non-square row/column equation split.

    See Also
    --------
    estat_vif : Variance inflation factors.

    Notes
    -----
    Mirrors Stata's ``estat vce``. Stata prints zeros on the correlation
    matrix's diagonal (``, correlation``) and the lower triangle only;
    ``block``/``diag`` captions and cell formatting were measured against
    StataNow 19.5 after ``sureg``.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        mat = estat_vce(model)                       # Stata: estat vce
        str(mat)
    """

    # `VARResults` AND `VECMResults` DO NOT CARRY `param_names`; they expose `stata_param_names`,
    # which is the same list already put in Stata's equation-by-equation order. Falling back to it
    # makes `estat vce` work after `var`, where Stata prints a covariance table.
    raw_names = getattr(result, "param_names", None)
    if raw_names is None:
        raw_names = getattr(result, "stata_param_names", None)
    if raw_names is None:
        raise TypeError(
            "estat vce needs a fitted result exposing param_names or stata_param_names; got "
            f"{type(result).__name__}"
        )
    raw_names = list(raw_names)

    # Stata prints the matrix in the SAME row order as the coefficient table, where
    # ``_cons`` comes last.  Without this the two tables of one analysis disagreed on
    # the order as well as on the separator, so ``names[i]`` referred to different
    # parameters in each -- and the matrix still looked perfectly square.
    order = _stata_order_of(result, len(raw_names))
    names = [_display_name(raw_names[index]) for index in order]

    _cov = getattr(result, "cov_params", None)
    cov = np.asarray(_cov() if callable(_cov) else _cov, dtype=float)
    if len(order) == cov.shape[0] and order != list(range(len(order))):
        cov = cov[np.ix_(order, order)]

    # ``equation()`` SELECTS A SUBMATRIX; it never recomputes anything. ``estat_vce.sthlp:82-87``
    # also says it "implies block if diag is not specified", so the selection is enough on its own.
    # MEASURED on StataNow 19.5 after `sureg (y1 x1 x2) (y2 x1 x3)`: the full table is a 6x6 with
    # `y1:` and `y2:` prefixes, and `estat vce, equation(y1)` prints the 3x3 `y1` block.
    if equation is not None:
        row_equations, column_equations = _parse_equation_spec(equation)
        available = {_equation_of(name) for name in names}
        available.discard("")
        for requested in (row_equations or []) + (column_equations or []):
            if requested not in available:
                raise ConsistencyError(
                    f"estat vce: equation {requested!r} is not in the model; available equations "
                    f"are {sorted(available)}"
                )
        row_index = [
            index
            for index, name in enumerate(names)
            if not row_equations or _equation_of(name) in row_equations
        ]
        column_index = [
            index
            for index, name in enumerate(names)
            if not column_equations or _equation_of(name) in column_equations
        ]
        if not row_index or not column_index:
            raise ConsistencyError(
                "estat vce: equation() selected no coefficients"
            )
        truncated_names = [names[index] for index in row_index]
        # A row/column split (`eqlist1 \ eqlist2`) can produce a non-square view; `VceMatrix` is
        # symmetric by construction, so only the square case is supported and the split form is
        # reported rather than silently squared.
        if len(row_index) != len(column_index):
            raise UnsupportedError(
                "estat vce: a row/column equation split produces a non-square view, which is not "
                "implemented; list the same equations for both sides"
            )
        cov = cov[np.ix_(row_index, column_index)]
        names = truncated_names
    # `block`/`diag` group the PRINTED table by equation. This used to be a bare `pass` with a note
    # claiming the renderer "derives grouping from the names themselves" -- it did not, so both options
    # were accepted and changed nothing. See `VceMatrix.group`.
    group_mode = "diag" if diag else ("block" if block else "")
    if not correlation:
        return VceMatrix(
            names,
            cov,
            "covariance",
        group=group_mode,
        model_label=str(getattr(result, "model_name", "") or ""),
        response_label=str(
            getattr(result, "response_name", None)
            or (getattr(result, "e", None) or {}).get("depvar")
            or ""
        ),
        )

    diagonal = np.sqrt(np.diag(cov))
    with np.errstate(divide="ignore", invalid="ignore"):
        scale = np.where(diagonal > 0, diagonal, np.nan)
        corr = cov / np.outer(scale, scale)
    # A variable is not correlated with itself in Stata's ``vce, correlation``.
    corr = np.asarray(corr, dtype=float)
    np.fill_diagonal(corr, 0.0)
    return VceMatrix(
        names,
        corr,
        "correlation",
        group=group_mode,
        model_label=str(getattr(result, "model_name", "") or ""),
        response_label=str(
            getattr(result, "response_name", None)
            or (getattr(result, "e", None) or {}).get("depvar")
            or ""
        ),
    )
