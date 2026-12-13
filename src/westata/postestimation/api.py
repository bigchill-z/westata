"""User-facing postestimation entry points.

Two audiences are served here:

* **Stata users** get ``results.test(...)`` / ``results.lincom(...)`` that accept
  coefficient names and print ``( 1) x1 = 0`` / ``F( 1, 71) = ...`` the way
  Stata does.
* **statsmodels users** get ``results.wald_test(R, q, scalar=True)`` with the
  same semantics as ``statsmodels``' method, so existing downstream code works.

The Stata parsing is deliberately small: coefficient names, ``*`` wildcards,
``a = b`` and ``a = b = c`` equality chains, and integer/float constants.  It
is not a general expression parser, and anything it cannot parse raises
``ValueError`` instead of guessing.
"""

from __future__ import annotations

from westata._level import normalize_level

import re
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.postestimation.lincom import LincomResults, run_lincom
from westata.postestimation.tests import (
    WaldTest,
    build_contrast,
    describe_constraint,
    resolve_names,
    run_wald_test,
)

__all__ = [
    "lincom_as_stata",
    "statsmodels_wald_test",
    "test_as_stata",
]

_NUMBER = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")


def _constraint_with_constant(expression: str, constant: float) -> str:
    """Render ``expr + c`` the way Stata labels it: ``expr = -c``.

    Stata moves the constant to the right-hand side and prints
    ``( 1)  2*weight - 3*foreign = -10``; the ``+ 10`` disappears from the left
    because it is folded into the right-hand side.  ``lincom 10`` (a constant
    only) prints ``10 = 0``.
    """

    symbolic: list[str] = []
    for sign, body in _split_signed_terms(expression):
        if _NUMBER.match(body):
            continue
        symbolic.append(("- " if sign < 0 else "+ ") + body)
    if not symbolic:
        return f"{expression.strip()} = 0"
    rendered = " ".join(symbolic).lstrip("+").strip()
    return f"{rendered} = {-constant:g}"


def _dist_and_df(result: Any) -> tuple[str, float]:
    dist = "z" if getattr(result, "dist", "t") == "z" else "t"
    df_resid = float(getattr(result, "df_resid", float("nan")))
    return dist, df_resid


def _split_expansion_terms(side: str, names: Sequence[str]) -> list[str]:
    """Split a term list into individual coefficient references.

    A wildcard such as ``x*`` expands to *several separate* constraints in
    Stata's ``test`` syntax (``test x*`` is a joint test that each is zero),
    whereas ``x1 + x2`` is a single linear combination.  This distinction is
    the reason the splitter returns a list of references rather than a single
    term dictionary.
    """

    references: list[str] = []
    # Split on whitespace first so ``"x1 x2"`` stays two references, then split
    # each chunk on signs so ``"x1+x2"`` also works.
    for chunk in side.split():
        for token in re.findall(r"[+-]?[^+-]+", chunk):
            body = token.lstrip("+-")
            if "*" in body and not body.split("*", 1)[1]:
                positions = resolve_names([body], names)
                references.extend(names[position] for position in positions)
            else:
                references.append(token)
    return references


def _split_signed_terms(side: str) -> list[tuple[float, str]]:
    """Split ``"2*x - 3*y + 10"`` into ``[(+2, "2*x"), (-3*? ...)]`` pairs.

    A ``+``/``-`` separates terms unless it belongs to a floating-point exponent
    (``1e-3``) or sits inside brackets (``C(g)[T.1]``).  This matters because
    Stata's expressions contain both: ``lincom 2*weight - 3*foreign + 1e3`` is a
    single expression, not six.
    """

    compact = side.replace(" ", "")
    if not compact:
        raise ValueError("empty side in hypothesis")

    tokens: list[tuple[float, str]] = []
    sign = 1.0
    body: list[str] = []
    depth = 0

    def flush() -> None:
        nonlocal sign
        text = "".join(body).strip()
        if text:
            tokens.append((sign, text))
        body.clear()
        sign = 1.0

    for index, char in enumerate(compact):
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth = max(depth - 1, 0)

        exponent_sign = (
            char in "+-"
            and depth == 0
            and body
            and body[-1] in "eE"
            and index + 1 < len(compact)
            and (compact[index + 1].isdigit() or compact[index + 1] == ".")
        )
        if char in "+-" and depth == 0 and not exponent_sign:
            # A leading sign belongs to the first term; otherwise it starts a
            # new one.
            flush()
            sign = -1.0 if char == "-" else 1.0
            continue
        body.append(char)
    flush()

    if not tokens:
        raise ValueError(f"cannot parse {side!r}")
    return tokens


def _split_linear_form(
    side: str, names: Sequence[str]
) -> tuple[dict[int, float], float]:
    """Parse one side of a hypothesis into ``(coefficient weights, constant)``.

    Stata's ``lincom``/``test`` accept a bare numeric constant anywhere in the
    expression and move it to the right-hand side::

        lincom 2*weight - 3*foreign + 10   ->   (1) 2*weight - 3*foreign = -10
        test   weight + 10 = 0             ->   (1) weight = -10

    The constant shifts the estimate but never touches the variance, which is
    why ``lincom 2*weight - 3*foreign + 10`` has exactly the same standard error
    as ``lincom 2*weight - 3*foreign`` (14.9369115 vs 4.9369115, both
    ``se = 3.2272271``; verified on StataNow 19.5).
    """

    terms: dict[int, float] = {}
    constant = 0.0

    for sign, body in _split_signed_terms(side):
        if "*" in body:
            coefficient, variable = body.split("*", 1)
            # ``2*x`` is a weighted term; ``x*`` is a varlist wildcard (Stata
            # shorthand), recognised by an empty right-hand side.
            if not variable:
                weight = sign
                positions = resolve_names([body], names)
            elif not _NUMBER.match(coefficient):
                raise ValueError(
                    f"only numeric weights are supported in {body!r}; "
                    "write 2*x rather than x*2"
                )
            else:
                weight = sign * float(coefficient)
                positions = resolve_names([variable], names)
        elif _NUMBER.match(body):
            constant += sign * float(body)
            continue
        else:
            weight = sign
            positions = resolve_names([body], names)

        for position in positions:
            terms[position] = terms.get(position, 0.0) + weight

    return terms, constant


def _split_terms(side: str, names: Sequence[str]) -> dict[int, float]:
    """Parse ``"a + b - 2*c"`` into ``{position: coefficient}``.

    Constants are rejected here: this is the path used by a bare ``test x1 x2``
    list, where Stata treats each token as a coefficient name and answers a
    constant with ``r(111) '<n>' not found``.  Expressions with an ``=`` go
    through :func:`_split_linear_form`, which does accept constants.
    """

    terms, constant = _split_linear_form(side, names)
    if constant != 0.0:
        raise ValueError(
            f"constant {constant:g} is not a coefficient reference; put it on the "
            "right-hand side of '=' (Stata: r(111) '<n>' not found)"
        )
    return terms


def _parse_hypothesis(
    spec: str, names: Sequence[str]
) -> tuple[list[dict[int, float]], list[float], str]:
    """Parse one ``test`` specification into rows of ``Rb = r``."""

    if "=" not in spec:
        # ``test x1 x2`` and ``test x*`` are joint tests that *each* is zero,
        # not a test of their sum.
        parts = _split_expansion_terms(spec, names)
        if len(parts) > 1:
            return [ _split_terms(part, names) for part in parts], [0.0] * len(parts), ""
        terms = _split_terms(spec, names)
        return [terms], [0.0], ""

    sides = [chunk.strip() for chunk in spec.split("=")]
    if any(not chunk for chunk in sides):
        raise ValueError(f"cannot parse hypothesis {spec!r}")

    # "a = b = c" is a chain of pairwise equalities against the first term.
    rows: list[dict[int, float]] = []
    rhs: list[float] = []

    left_terms, left_const = _split_linear_form(sides[0], names)
    for other in sides[1:]:
        other_terms, other_const = _split_linear_form(other, names)
        row: dict[int, float] = {}
        for position, weight in left_terms.items():
            row[position] = row.get(position, 0.0) + weight
        for position, weight in other_terms.items():
            row[position] = row.get(position, 0.0) - weight
        rows.append(row)
        # ``a + c1 = b + c2`` tests ``a - b = c2 - c1``.
        rhs.append(other_const - left_const)

    return rows, rhs, ""


def _is_factor_reference(spec: str) -> bool:
    """True when ``spec`` names a FACTOR COEFFICIENT rather than one or more hypotheses.

    A coefficient from a categorical term is spelled ``C(var)[T.level]`` (or ``C(var)[2]``), so the
    parentheses belong to the name. Telling these apart matters because the two forms are otherwise
    indistinguishable: both contain '(' and ')'.
    """

    stripped = spec.strip()
    if not stripped.startswith("C("):
        return False
    # A real hypothesis never has a '[' straight after the closing paren of C(...).
    close = stripped.find(")")
    return close != -1 and stripped[close + 1 :].lstrip().startswith("[")


def _is_parenthesised_hypothesis(spec: str) -> bool:
    """True when ``spec`` uses Stata's '(a = 0) (b = 0)' grouping.

    Requires the string to START with '(' after whitespace, which excludes expressions that merely
    contain parentheses somewhere -- ``C(foreign)[T.Foreign]`` starts with a name, not a group.
    The earlier attempt also checked that each split fragment appeared verbatim inside
    parentheses; that broke on the padded spelling ``( s = 0 )``, where the fragment is ' s = 0 '.
    """

    stripped = spec.strip()
    return stripped.startswith("(") and stripped.rstrip().endswith(")")


def _split_parenthesised(spec: str) -> list[str]:
    """Split ``"(a = 0) (b = 0)"`` into its top-level parenthesised groups.

    Stata wraps each restriction in parentheses when the hypothesis is written in that style, and
    the wrapper is NOT part of the expression -- ``test (s = 0) (expr = 0)`` prints the same two
    constraints and the same F as ``test (s=0) (expr=0)`` and as ``test s expr``. Text outside the
    groups is kept as its own fragment, so ``"x1 (a = 0)"`` still parses both parts.
    """

    groups: list[str] = []
    depth = 0
    start = 0
    for index, character in enumerate(spec):
        if character == "(":
            if depth == 0:
                # Flush whatever preceded this group (usually whitespace, sometimes a bare term).
                leading = spec[start:index].strip()
                if leading:
                    groups.append(leading)
                start = index + 1
            depth += 1
        elif character == ")":
            depth = max(depth - 1, 0)
            if depth == 0:
                groups.append(spec[start:index].strip())
                start = index + 1
    trailing = spec[start:].strip()
    if trailing:
        groups.append(trailing)
    return [group for group in groups if group]


def test_as_stata(
    result: Any,
    *specs: Any,
    coef: bool = False,
    mtest: str | None = None,
    df: int | None = None,
) -> WaldTest | dict[str, Any]:
    """Wald test of one or more linear hypotheses; Stata ``test``.

    Parameters
    ----------
    result : estimation result
        Any estimation result exposing ``params``, ``param_names`` and
        ``cov_params()`` (every westata estimator does).
    *specs : str
        Each argument is a Stata-style hypothesis.  A bare coefficient list
        (``"x1 x2"``) tests that all are zero; an equality chain (``"x1 = x2"``)
        tests that difference.  Multiple specs are tested jointly.
    coef : bool, default=False
        Stata's ``coef`` option: also return the constrained estimates
        ``b_c = b - V R'(RVR')^-1(Rb - r)`` and ``V_c = V - VR'(RVR')^-1 RV``.
    mtest : {'bonferroni', 'holm', 'sidak', 'noadjust'} or None, optional
        Stata's ``mtest()``: request per-restriction adjusted p-values.
        Enum source: ``westata.postestimation.mtest.MTEST_METHODS``.
    df : int or None, optional
        Stata's ``df(#)``: denominator degrees of freedom; supplied with
        ``coef`` it switches inference to F.  ``None`` keeps the model's own
        distribution.  Stata equivalent: ``df(#)``.

    Returns
    -------
    WaldTest or dict
        Without ``mtest``, a ``WaldTest`` (``.statistic``, ``.df``,
        ``.pvalue``, and ``.constrained_params``/``.constrained_cov`` with
        ``coef=True``).  With ``mtest``, a dict with ``"joint"``, ``"rows"``
        (per-restriction tests) and ``"method"`` (the adjustment name).

    Raises
    ------
    ValueError
        When no hypothesis is given, an unknown ``mtest`` method is used, or
        a restriction cannot be parsed.

    Notes
    -----
    Mirrors Stata's ``test``.  Multiple restrictions may be comma-separated
    within one string (``"x1 = 0, x2 = 0"``) or passed separately, as Stata
    accepts both.  ``df(#)`` switches the reference distribution to F; figures
    were transcribed from Stata's documented behavior, not independently
    measured here.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = test_as_stata(model, "x1 = 0", "x2 = 0")  # Stata: test x1 = 0, x2 = 0
        res.statistic, res.pvalue
    """

    if not specs:
        raise ValueError("test requires at least one hypothesis")

    # Stata separates multiple constraints with a COMMA inside one string:
    # ``test x1 = 0, x2 = 0`` is a joint test of two restrictions.  Treating the whole
    # string as one hypothesis made the parser read ``0,x2`` as a coefficient name and
    # fail with a KeyError.  Splitting here means both spellings work:
    # ``test("x1 = 0, x2 = 0")`` and ``test("x1 = 0", "x2 = 0")``.
    #
    # Stata ALSO accepts each restriction wrapped in parentheses, which is required when a
    # constraint itself contains a comma: ``test (x1 = 0) (x2 = 0)``.  Without this branch the
    # whole string reached the parser as one spec and ``(x1`` was read as a coefficient name,
    # raising ``KeyError: coefficient '(s' not found`` -- measured on grilic.dta in round 160.
    expanded: list[Any] = []
    for spec in specs:
        if isinstance(spec, str) and _is_factor_reference(spec):
            # ``C(foreign)[T.Foreign]`` CONTAINS parentheses that are part of a COEFFICIENT NAME,
            # not Stata's grouping syntax. Round 160 added the parenthesised-hypothesis branch and
            # this case slipped through it: the splitter returned ['C', 'foreign', '[T.Foreign]'],
            # and `test` then failed with "coefficient 'C' not found" for a name that was present.
            # The README regression guard caught it in round 182.
            expanded.append(spec)
        elif isinstance(spec, str) and _is_parenthesised_hypothesis(spec):
            expanded.extend(
                part.strip() for part in _split_parenthesised(spec) if part.strip()
            )
        elif isinstance(spec, str) and "," in spec:
            expanded.extend(part for part in spec.split(",") if part.strip())
        else:
            expanded.append(spec)
    specs = tuple(expanded)
    if not specs:
        raise ValueError("test requires at least one hypothesis")

    names = list(result.param_names)
    params = np.asarray(result.params, dtype=float)
    cov = result.cov_params()

    rows: list[dict[int, float]] = []
    rhs: list[float] = []
    for spec in specs:
        if not isinstance(spec, str):
            raise TypeError(f"hypothesis must be a string, got {type(spec).__name__}")
        spec_rows, spec_rhs, _ = _parse_hypothesis(spec, names)
        rows.extend(spec_rows)
        rhs.extend(spec_rhs)

    R, r = build_contrast(len(names), rows, rhs)
    dist, df_resid = _dist_and_df(result)
    # `df(#)` OVERRIDES THE DENOMINATOR DEGREES OF FREEDOM WITHOUT TOUCHING THE STATISTIC.
    # MEASURED on StataNow 19.5 (`regress y x1 x2` then `test x1 = 0`): the F statistic is 51.86
    # whatever df is given -- only the tail changes. Default `F(1, 197)` p 0.0000; `df(1)` gives
    # `F(1, 1)` p 0.0878; `df(10)` gives `F(1, 10)` p 0.0000. `testnl` already has the same
    # parameter with the same semantics, so this closes the asymmetry between the two.
    if df is not None:
        _requested = int(df)
        if _requested < 1:
            raise ValueError(f"test: df must be at least 1; got {df!r}")
        df_resid = float(_requested)
    constraint = describe_constraint(R, r, names, zero_rhs=bool(np.all(r == 0)))

    outcome = run_wald_test(
        params, cov, R, r, dist=dist, df_resid=df_resid, constraint=constraint
    )
    # `mtest()` REPORTS EACH CONSTRAINT SEPARATELY with its p-value adjusted for multiplicity, plus the
    # joint test. MEASURED on StataNow 19.5, `test x1 x2 x3, mtest(bonferroni)` prints one row per
    # restriction and then an `All` row holding the joint test computed above.
    #
    # The restriction list is rebuilt here rather than reusing `specs`, because `specs` has already been
    # collapsed for the JOINT test: `"x1 x2 x3"` is one spec there (it is one joint hypothesis) but three
    # restrictions for `mtest`. Splitting a bare coefficient list on whitespace, and a comma list on commas,
    # is the rule Stata applies.
    if mtest is not None:
        from westata.postestimation.mtest import MTEST_METHODS, adjust_pvalues

        method = str(mtest).strip().lower()
        if method not in MTEST_METHODS:
            raise ValueError(
                "test: mtest() accepts " + ", ".join(MTEST_METHODS) + "; got " + repr(mtest)
            )
        pieces = []
        for spec in specs:
            text = str(spec)
            if "," in text:
                pieces.extend(part.strip() for part in text.split(",") if part.strip())
            elif "=" not in text and len(text.split()) > 1:
                pieces.extend(text.split())
            else:
                pieces.append(text)
        table = []
        for position, piece in enumerate(pieces):
            try:
                single = test_as_stata(result, piece)
            except Exception:
                continue
            table.append(
                {
                    "index": position + 1,
                    "restriction": piece,
                    "statistic": float(single.statistic),
                    "pvalue": float(single.pvalue),
                    "df": float(getattr(single, "df", 1.0)),
                }
            )
        if table:
            adjusted = adjust_pvalues([row["pvalue"] for row in table], method)
            for row, value in zip(table, adjusted):
                row["pvalue_adjusted"] = float(value)
            outcome = {"joint": outcome, "rows": table, "method": method}


    if not coef:
        return outcome

    # [R] test: two-step constrained estimates.
    middle = R @ cov @ R.T
    correction = cov @ R.T @ np.linalg.pinv(middle)
    constrained = params - correction @ (R @ params - r)
    constrained_cov = cov - correction @ R @ cov
    return {
        "test": outcome,
        "params": pd.Series(constrained, index=names),
        "cov": constrained_cov,
    }


#: Ratio labels Stata accepts on `lincom`/`nlcom`, each as the column header it prints. MEASURED on StataNow
#: 19.5: every one reports the SAME exponentiated value (1.619579 for `lincom x` after `regress y x`), so they
#: differ only in the word above the column -- which `LincomResults.eform_label` already renders.
_RATIO_LABELS: "dict[str, str]" = {
    "eform": "exp(b)",
    "or": "Odds ratio",
    "irr": "IRR",
    "rr": "RRR",
    "hr": "Haz. ratio",
    "shr": "SHR",
}



def lincom_as_stata(
    result: Any,
    expression: str,
    *,
    level: float = 0.95,
    eform: bool = False,
    ratio_label: str | None = None,
) -> Any:
    """Evaluate one linear combination (Stata ``lincom``).

    Parameters
    ----------
    result : estimation result
        Any estimation result exposing ``params``, ``param_names`` and
        ``cov_params()`` (every westata estimator does).
    expression : str
        A linear combination of coefficients, e.g. ``"2*x1 - 3*x2 + 10"``.
        A bare constant is moved to the right-hand side of the printed
        constraint and added to the estimate, never entering :math:`L V L'`.
    level : float or None, optional
        Confidence level for the reported interval; a fraction in (0, 1) or a
        Stata-style percentage in (1, 100). Enum source: n/a (validated by
        ``westata._level.normalize_level``). Stata equivalent: ``level(#)``.
    eform : bool, default=False
        Report the exponentiated combination and interval, as Stata's
        ``lincom, eform``.
    ratio_label : {'eform', 'or', 'irr', 'rr', 'hr', 'shr'} or None, optional
        Header word for the exponentiated result (Stata's ``or``/``irr``/
        ``rr``/``hr``/``shr`` options), which implies ``eform=True``.
        Enum source: n/a (no named constant; validated inline via
        ``_RATIO_LABELS`` in ``westata.postestimation.api``).

    Returns
    -------
    LincomResults
        ``.estimate`` is the combination (or its exponent when
        ``eform``/``ratio_label`` is used), ``.se`` its standard error,
        ``.ci_lower``/``.ci_upper`` the confidence bounds at ``level``, and
        ``.eform`` records whether exponentiation was applied -- the same
        container ``lincom`` returns.

    Raises
    ------
    ValueError
        When ``level`` is outside [10, 99.99] (as Stata refuses), when
        ``expression`` contains ``=``, or when ``ratio_label`` is unknown.

    See Also
    --------
    test_as_stata : Wald test of linear hypotheses (Stata ``test``).

    Notes
    -----
    Mirrors Stata's ``lincom``.  A bare constant shifts the estimate but not
    the variance; the Stata ``level()`` bound [10, 99.99] is enforced via the
    shared normalizer.  Example figures were measured on StataNow 19.5
    (``lincom 2*weight - 3*foreign + 10`` gave 14.9369115 with
    ``se = 3.2272271``).

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = lincom_as_stata(model, "x1 + x2", eform=True)  # Stata: lincom x1 + x2, eform
        res.estimate, res.ci_lower
    """

    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99] AND THIS PATH WAS NOT CHECKING IT. MEASURED on
    # StataNow 19.5: `lincom x, level(9.99)` answers r(198) "level() must be between 10 and 99.99
    # inclusive"; here level=0.015 was accepted and produced a near-zero-width interval. The shared
    # helper is used so the bound cannot drift from `margins`, which had the same gap.
    level = normalize_level(level)

    # THE RATIO OPTIONS ARE HEADERS, NOT DIFFERENT ARITHMETIC. `or`/`irr`/`rr`/`hr`/`shr` all report the
    # same exponentiated value as `eform` -- measured, 1.619579 for `lincom x` -- so they only choose the
    # word above the column. `ratio_label` carries that word and implies the exponentiation.
    _label = _RATIO_LABELS.get(str(ratio_label).strip().lower()) if ratio_label else None
    if ratio_label and _label is None:
        raise ValueError(
            "lincom: ratio_label accepts " + ", ".join(sorted(_RATIO_LABELS)) + "; got " + repr(ratio_label)
        )
    if _label:
        eform = True

    names = list(result.param_names)
    if "=" in expression:
        raise ValueError(
            "lincom does not accept an equals sign; use results.test() for "
            "hypotheses"
        )
    if "," in expression:
        # ``lincom.sthlp``'s syntax is ``lincom exp [, options]`` -- ONE expression.
        # A comma there separates the expression from OPTIONS, never a second
        # expression, so ``lincom "x1 + x2, x1 - x2"`` is not a Stata request at all.
        # Without this check the parser read ``x2,x1`` as a coefficient name and raised
        # a bare KeyError, which says nothing about the real problem.
        raise ValueError(
            "lincom evaluates ONE linear combination; a comma separates the "
            "expression from its options (lincom.sthlp: syntax is "
            "'lincom exp [, options]'), never a second expression.  To test several "
            "combinations use results.test(), which takes them comma-separated: "
            "test 'x1 + x2 = 0, x1 - x2 = 0'."
        )
    terms, constant = _split_linear_form(expression, names)
    weights = np.zeros(len(names), dtype=float)
    for position, weight in terms.items():
        weights[position] = weight

    dist, df_resid = _dist_and_df(result)
    params = np.asarray(result.params, dtype=float)
    cov = result.cov_params()

    # The standard error depends on the weights only, so it comes from the
    # shared implementation; the constant is then applied to the point estimate
    # and the interval, exactly as Stata prints the constraint
    # ``2*weight - 3*foreign = -10`` with ``se`` unchanged.
    unshifted = run_lincom(
        params,
        cov,
        weights,
        dist=dist,
        df_resid=df_resid,
        expression=f"{expression} = 0",
        level=level,
        eform=False,
        # Stata heads the table with the DEPENDENT VARIABLE ("consumption | Coefficient
        # ..."), not a blank cell. Without this the header's left column stayed empty.
        response_name=str(
            getattr(result, "response_name", None)
            or (getattr(result, "e", None) or {}).get("depvar")
            or ""
        ),
    )
    if constant == 0.0 and not eform:
        return unshifted

    linear = float(weights @ params) + constant
    std_err = unshifted.std_err
    alpha = 1.0 - level
    if dist == "z":
        critical = float(stats.norm.ppf(1.0 - alpha / 2.0))
        statistic = linear / std_err if std_err > 0 else float("nan")
        pvalue = float(2.0 * stats.norm.sf(abs(statistic)))
        df_value: float | None = None
    else:
        critical = float(stats.t.ppf(1.0 - alpha / 2.0, df_resid))
        statistic = linear / std_err if std_err > 0 else float("nan")
        pvalue = float(2.0 * stats.t.sf(abs(statistic), df_resid))
        df_value = float(df_resid)

    estimate = linear
    lower = linear - critical * std_err
    upper = linear + critical * std_err
    if eform:
        estimate = float(np.exp(linear))
        # THE STANDARD ERROR IS EXPONENTIATED TOO, by the delta method: se(exp(b)) = exp(b) * se(b).
        # MEASURED on StataNow 19.5 (`logit ybin x` then `lincom x, or`): 1.861878 with se .2597001, while the
        # untransformed se was .1394829 and .1394829 * 1.861878 = .2597001. Leaving se alone -- which this did --
        # prints a ratio of 7.16 instead of z = 4.46, because z is computed from the UNtransformed pair.
        std_err = float(estimate * std_err)
        lower = float(np.exp(lower))
        upper = float(np.exp(upper))

    constraint = (
        expression if constant == 0.0 else _constraint_with_constant(expression, constant)
    )
    return LincomResults(
        estimate=estimate,
        std_err=std_err,
        statistic=statistic,
        pvalue=pvalue,
        ci_lower=lower,
        ci_upper=upper,
        distribution=dist,
        df=df_value,
        expression=constraint,
        eform=eform,
        # ONLY AN EXPLICIT RATIO LABEL IS FORCED HERE. With `eform` alone the summary decides the word
        # from the MODEL -- `logit ..., eform` must print "Odds ratio", not "exp(b)". Forcing "exp(b)"
        # made a logit's eform table misreport its own heading, which the existing tests caught.
        **({"eform_label": _label} if _label else {}),
        label="(1)",
        # THE RESPONSE NAME MUST BE CARRIED ACROSS THE REBUILD. `unshifted` has it, but this branch constructs a
        # NEW LincomResults and dropped it -- so `lincom x, or` printed an empty left column where Stata prints the
        # dependent variable, shifting "Odds ratio" one column right (16 instead of 15).
        response_name=str(getattr(unshifted, "response_name", "") or ""),
    )


def statsmodels_wald_test(
    result: Any, R: Any, q: Any = None, scalar: bool = True
) -> Any:
    """statsmodels-compatible ``wald_test``.

    ``scalar=True`` returns an F test with ``df_num = q`` and
    ``df_denom = df_resid`` (statsmodels' default); ``scalar=False`` returns a
    chi2 test, which matches ``statsmodels``' ``scalar=False`` behaviour.
    """

    names = list(result.param_names)
    R_arr = np.atleast_2d(np.asarray(R, dtype=float))
    if R_arr.shape[1] != len(names):
        raise ValueError(
            f"R must have {len(names)} columns (one per parameter), got "
            f"{R_arr.shape[1]}"
        )
    q_arr = (
        np.zeros(R_arr.shape[0], dtype=float)
        if q is None
        else np.atleast_1d(np.asarray(q, dtype=float))
    )
    if q_arr.shape != (R_arr.shape[0],):
        raise ValueError(
            f"q must have {R_arr.shape[0]} entries, got shape {q_arr.shape}"
        )

    params = np.asarray(result.params, dtype=float)
    cov = result.cov_params()
    constraint = describe_constraint(R_arr, q_arr, names)
    df_resid = float(result.df_resid)

    if scalar:
        return run_wald_test(
            params,
            cov,
            R_arr,
            q_arr,
            dist="t",
            df_resid=df_resid,
            constraint=constraint,
        )
    return run_wald_test(
        params,
        cov,
        R_arr,
        q_arr,
        dist="z",
        df_resid=df_resid,
        constraint=constraint,
    )
