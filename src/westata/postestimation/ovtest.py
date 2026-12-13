"""Ramsey's RESET test for omitted variables: Stata's ``estat ovtest``.

Transcribed from ``ovtest.ado`` (StataNow 19.5, v2.7.0).  The default path
(``freset``, which Stata takes whenever ``rhs`` is not given) is:

.. code-block:: stata

    quietly _predict double `yh' if `use'
    summ `yh'
    replace `yh' = (`yh' - r(min)) / (r(max) - r(min))    // rescale to [0,1]
    gen float `yh2' = `yh'*`yh'
    gen float `yh3' = `yh'*`yh'*`yh'
    gen float `yh4' = `yh'*`yh'*`yh'*`yh'
    _regress `lhs' `varlist' `yh2' `yh3' `yh4' `wgtexp' if `use'
    test `yh2' `yh3' `yh4'

so the test is a joint F on the second, third and fourth powers of the
**rescaled** fitted values, added to the original regressors.

The rescaling to ``[0, 1]`` is not cosmetic: ``yh^4`` on a raw fitted value in
the hundreds overflows the useful range and makes the auxiliary design
ill-conditioned, while on a ``[0, 1]`` scale the four powers span a sane basis.
Dropping it changes the test statistic.

``estat ovtest, rhs`` takes the alternative path and uses powers of the *right-
hand-side variables* instead (``ovtest.ado``'s ``else`` branch): every continuous
regressor is rescaled to ``[0, 1]`` and contributes ``x^2, x^3, x^4``; indicator
variables (all values in ``{0, 1}``) contribute only the variable itself.  When
no continuous regressor remains, Stata reports "powers of all explanatory
variables collinear" and the test is not possible.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
from scipy import stats
from westata.postestimation.names import is_constant_name

#: The constant-name test lives in `names.py` (R6.1).
_is_constant = is_constant_name

__all__ = ["OvTestResults", "estat_ovtest"]


#: The RESET test always uses the 2nd, 3rd and 4th powers.
_POWERS = (2, 3, 4)



class OvTestResults:
    """Ramsey's RESET test.

    Returned by :func:`estat_ovtest` (``ovtest.ado``).

    Attributes
    ----------
    statistic : float
        F statistic (``r(F)``). This is a computed value, not a categorical
        field; there is no named constant. Enum source: n/a (computed F
        statistic, validated inline in ovtest).
    df : float
        Numerator degrees of freedom (``r(df)``).
    df_denom : float
        Denominator degrees of freedom (``r(df_r)``).
    pvalue : float
        Upper-tail p-value (``r(p)``).
    omitted : str
        Human-readable description of what the powers were taken of, matching
        Stata's ``Omitted:`` line.
    dropped : tuple of str
        Columns the auxiliary regression could not identify, each producing a
        ``note: <name> omitted because of collinearity.`` line above the table.
    ambiguous : bool
        Whether the auxiliary design contains an exact tie, making ``df``
        dependent on column order (Stata's internal reordering may differ).

    See Also
    --------
    estat_ovtest : Compute this result.
    linktest : Pregibon's link test for specification error.

    Notes
    -----
    Corresponds to Stata's ``estat ovtest`` (``ovtest.ado``), a joint F on the
    2nd/3rd/4th powers of rescaled fitted values (or RHS variables with
    ``rhs=True``). The rescaling to ``[0,1]`` is transcribed from the ado and
    changes the statistic if omitted; printed values were measured against
    StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_ovtest(model)        # Stata: estat ovtest
        res.statistic, res.pvalue
    """

    __slots__ = (
        "statistic",
        "df",
        "df_denom",
        "pvalue",
        "omitted",
        "dropped",
        "ambiguous",
    )

    def __init__(
        self,
        *,
        statistic: float,
        df: float,
        df_denom: float,
        pvalue: float,
        omitted: str,
        dropped: Sequence[str] = (),
        ambiguous: bool = False,
    ) -> None:
        self.statistic = float(statistic)
        self.df = float(df)
        self.df_denom = float(df_denom)
        self.pvalue = float(pvalue)
        self.omitted = str(omitted)
        #: Columns the auxiliary regression could not identify, in the order Stata reports them.
        #: Each produces a "note: <name> omitted because of collinearity." line ABOVE the table.
        self.dropped = tuple(str(name) for name in dropped)
        #: True when the auxiliary design contains an EXACT TIE -- two columns that become the
        #: same vector once a common basis is partialled out -- so which one is omitted depends
        #: on the order the columns are swept, which Stata decides with an internal reordering
        #: that can differ from run to run (StataCorp, Statalist 2004-05/msg00057). When this is
        #: set, ``df`` may differ from a given Stata run by the number of tied pairs.
        self.ambiguous = bool(ambiguous)

    def __repr__(self) -> str:
        return (
            f"<OvTestResults F({self.df:g}, {self.df_denom:g})="
            f"{self.statistic:.4g} p={self.pvalue:.4g}>"
        )

    def __str__(self) -> str:
        """Reproduce ``estat ovtest`` exactly::

            Ramsey RESET test for omitted variables
            Omitted: Powers of fitted values of consumption
            H0: Model has no omitted variables
            F(3, 23) =   3.08
            Prob > F = 0.0474

        The label column is NOT padded to a fixed width -- ``F(3, 23)`` is followed straight
        away by `` = `` and the value right-aligned in eight. Left-aligning the label in a
        20-character field produced ``F(3, 23)             =     3.08``, which is the same
        numbers in a visibly different table.
        """

        label = f"F({self.df:g}, {self.df_denom:g})"
        # A COLLINEAR COLUMN EARNS A NOTE ABOVE THE TABLE, one line each, in the order the ado
        # prints them. Measured on grilic after a user adds expr2 = expr^2:
        #
        #     note: expr2 omitted because of collinearity.
        #     note: expr2^2 omitted because of collinearity.
        #     (blank)
        #     Ramsey RESET test for omitted variables
        #
        # The default path never produces one -- it fits powers of a single fitted-value vector,
        # which cannot duplicate a regressor -- so this stays empty there.
        notes = [
            f"note: {name} omitted because of collinearity." for name in self.dropped
        ]
        # AN EXACT TIE IN THE AUXILIARY DESIGN MAKES df ORDER-DEPENDENT. The numbers below are
        # still the ones this design yields, but Stata's default resolves the tie with an
        # internal column reordering, so its df can differ by the number of tied pairs. Said
        # here rather than left for the caller to discover: two datasets of identical structure
        # were measured to give different Stata answers. The line is marked with a leading
        # "warning:" so it cannot be mistaken for one of Stata's own notes.
        if self.ambiguous:
            notes.append(
                "warning: the auxiliary design contains an exact tie between two columns, so "
                "which one is omitted depends on column order; Stata's df may differ."
            )
        return chr(10).join(
            notes
            + [
                "",
                "Ramsey RESET test for omitted variables",
                f"Omitted: Powers of {self.omitted}",
                "",
                "H0: Model has no omitted variables",
                "",
                # Both lines are 17 characters: the value is right-aligned in SIX after
                # "X = ". Seven characters made "F(3, 23) =    3.08" one column wider than
                # Stata's "F(3, 23) =   3.08".
                f"{label} = {self.statistic:>6.2f}",
                # THE Prob ROW IS AS WIDE AS THE F ROW ABOVE IT, and 'Prob' is right-aligned to that
                # width rather than indented by a fixed amount. Measured at two sample sizes:
                #
                #     n=200   'F(3, 194) =   1.63'   (18)   ' Prob > F = 0.1845'   (18)
                #     n=1500  'F(3, 1494) =   0.34'  (19)   '  Prob > F = 0.7969'  (19)
                #
                # The F row grows by one character when the degrees of freedom reach four digits, and the
                # Prob row grows with it. A fixed one-space indent is right for the first case only.
                " " * (len(f"{label} = {self.statistic:>6.2f}") - len(f"Prob > F = {self.pvalue:.4f}"))
                + f"Prob > F = {self.pvalue:.4f}",
            ]
        )

    def to_dict(self) -> dict[str, float]:
        """The ``r()`` scalars Stata returns."""

        return {
            "F": self.statistic,
            "df": self.df,
            "df_r": self.df_denom,
            "p": self.pvalue,
        }


def _rescale(values: np.ndarray) -> tuple[np.ndarray, bool]:
    """Rescale to ``[0, 1]``; second element reports whether it was constant."""

    low = float(values.min())
    high = float(values.max())
    if high == low:
        return values, True
    return (values - low) / (high - low), False


def _span_dependent(basis: np.ndarray, columns: Sequence[np.ndarray]) -> set[int]:
    """Indices among ``columns`` that add nothing beyond ``basis`` and the columns before them.

    This is ``_regress``'s omission rule, applied left to right: a column is dropped when the
    columns before it already span it.  Which block that is asked of matters, and
    ``ovtest.ado:166,420`` fixes the order as ``_regress lhs zlist rhs`` -- the GENERATED
    POWERS enter first and the user's regressors after them.

    Measured on grilic where the user added ``expr2 = expr^2``: the powers are laid down first,
    then ``expr2`` cannot be identified against them and Stata's note names it, while its own
    ``expr2^2`` was dropped earlier against ``expr^2``.  Handing this helper the finished model
    instead (powers weighed against the regressors) drops ``expr^`` and answers
    ``F(10, 741) = 1.27`` where Stata reports ``F(11, 741) = 1.73``.  Testing all twelve powers
    with no omission handling at all produced ``F(12, 739) = 1.9e+26``: the auxiliary design is
    singular (condition number 2e10) and the Wald form inverts it.

    The test is exact dependence, compared against the candidate's own magnitude, because the
    genuine duplicate here matches to the last bit while a merely-nearby column differs by 4.7e-08.
    """

    dependent: set[int] = set()
    accepted = [basis]
    for index, column in enumerate(columns):
        current = np.column_stack(accepted)
        scale = float(np.abs(column).max())
        if scale == 0.0:
            dependent.add(index)
            continue
        coefficients, *_ = np.linalg.lstsq(current, column, rcond=None)
        residual = column - current @ coefficients
        # A POWER IS DROPPED WHEN IT IS A POLYNOMIAL OF WHAT IS ALREADY IN THE MODEL, which is
        # not the same as being numerically equal to one column. `expr^2`, after Stata's
        # rescaling to [0, 1], is exactly a quadratic in the raw `expr`, so it lies in the span
        # of (1, expr, expr2) however different the two columns look -- the projection residual
        # is 4.7e-08 on a unit scale, i.e. rounding error, whereas an independent power leaves a
        # residual of order 1e-2. The threshold therefore sits far above machine epsilon and far
        # below any genuinely new direction.
        if float(np.abs(residual).max()) <= 1e-6 * scale:
            dependent.add(index)
        else:
            accepted.append(column[:, None])
    return dependent


def _has_exact_tie(columns: Sequence[np.ndarray]) -> bool:
    """True when the auxiliary design contains two columns that are the SAME direction.

    This is the condition that makes ``df`` depend on column order rather than on the design,
    and it fires on a Mincer-style fit where the user supplies ``exper2 = exper^2`` beside
    ``exper``. The nine generated powers then include both ``exper2^2`` and ``exper^4``, and
    those two are the same vector: their elementwise ratio measures 1.000000000 with a spread
    of 7.8e-16. (Both are monotone transforms of ``exper^4``, so they coincide outright rather
    than only after a basis is partialled.)

    The sweep must omit exactly one of such a pair, so WHICH one -- and therefore the df Stata
    prints -- depends on the order the columns are swept. Stata resolves that with an internal
    reordering it documents as able to differ run to run (Statalist 2004-05/msg00057), and two
    datasets of identical structure were measured to give df 7 and df 8 respectively. There is
    therefore no fixed answer to match; this helper lets the result say so.

    The check is on the CENTRED directions, so a duplicated regressor (``x1`` and an exact
    copy) also trips it. That is intentional: the two cases are indistinguishable numerically
    -- a copy is a proportional column -- and both make "which one goes" a labelling choice.
    Callers that consider a duplicate benign should not rely on this being selective.
    """

    if len(columns) < 2:
        return False
    matrix = np.column_stack([np.asarray(column, dtype=float).reshape(-1) for column in columns])
    magnitudes = np.abs(matrix).max(axis=0)
    usable = magnitudes > 0.0
    if int(usable.sum()) < 2:
        return False
    matrix = matrix[:, usable]

    centred = matrix - matrix.mean(axis=0)
    norms = np.linalg.norm(centred, axis=0)
    live = norms > 0.0
    if int(live.sum()) < 2:
        return False
    normalised = centred[:, live] / norms[live]
    cosines = np.abs(normalised.T @ normalised)
    np.fill_diagonal(cosines, 0.0)
    return bool(float(cosines.max()) >= 1.0 - 1e-10)


def _fit_and_test(
    y: np.ndarray, design: np.ndarray, tested: Sequence[int]
) -> tuple[float, float, float]:
    """OLS of ``y`` on ``design``; joint F on the ``tested`` columns."""

    coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
    fitted = design @ coefficients
    resid = y - fitted
    rss = float(resid @ resid)
    nobs, k = design.shape
    df_denom = float(nobs - k)
    df_num = float(len(tested))
    if df_denom <= 0:
        raise ValueError(
            "estat ovtest needs positive residual degrees of freedom; the "
            f"auxiliary regression has {nobs} observations and {k} parameters"
        )
    if rss <= 0.0:
        raise ValueError(
            "estat ovtest: the auxiliary regression fits exactly, so the F "
            "statistic is undefined"
        )
    # Wald form of the joint restriction, divided by df_num, matching Stata's
    # ``test`` after the auxiliary regression.
    cov = rss / df_denom * np.linalg.pinv(design.T @ design)
    sub = np.asarray(list(tested), dtype=int)
    b = coefficients[sub]
    v = cov[np.ix_(sub, sub)]
    wald = float(b @ np.linalg.solve(v, b))
    return wald / df_num, df_num, df_denom



def _fitted_label(result: Any) -> str:
    """``fitted values of <depvar>``, as ``estat ovtest`` prints it."""

    response = str(
        getattr(result, "response_name", None)
        or (getattr(result, "e", None) or {}).get("depvar")
        or ""
    ).strip()
    return f"fitted values of {response}" if response else "fitted values"


def estat_ovtest(
    result: Any,
    *,
    rhs: bool = False,
) -> OvTestResults:
    """Stata's ``estat ovtest`` (Ramsey RESET).

    A joint F test on powers of the fitted values (default) or of the
    right-hand-side variables (``ovtest.ado``). Fitted values are rescaled to
    ``[0,1]`` before taking the 2nd, 3rd and 4th powers; ``rhs=True`` is
    Stata's ``, rhs``.

    Parameters
    ----------
    result : fitted linear result
        A fitted linear result that retained its design and residuals.
    rhs : bool, default=False
        Stata's ``, rhs``: test powers of the right-hand-side variables instead
        of powers of the fitted values.

    Returns
    -------
    OvTestResults
        ``statistic``, ``df``, ``df_denom``, ``pvalue``, ``omitted``, ``dropped``
        and ``ambiguous``. ``to_dict()`` gives Stata's ``r()`` scalars.

    Raises
    ------
    ValueError
        When the design was not retained, when the fit has no constant (Stata's
        ``not appropriate after regress, nocons``, r(301), which
        ``ovtest.ado:7`` makes a precondition on both paths), when every
        regressor is an indicator (so no powers exist), or when the auxiliary
        fit has no residual df.

    See Also
    --------
    linktest : Pregibon's link test for specification error.
    estat_hettest : Heteroskedasticity test.

    Notes
    -----
    Mirrors Stata's ``estat ovtest`` (``ovtest.ado``). Adopted from the ado: the
    default rescales fitted values to ``[0,1]`` (dropping it changes the
    statistic), and ``, rhs`` skips indicator regressors. On a Mincer-style fit
    the auxiliary design can contain an exact tie; Stata's pre-sweep column
    reordering then makes ``df`` run-dependent, which the result flags rather
    than inventing a match.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_ovtest(model, rhs=True)  # Stata: estat ovtest, rhs
        res.statistic, res.df
    """

    design = getattr(result, "design_matrix", None)
    if design is None:
        raise ValueError(
            "estat ovtest needs the estimation design, which this result did "
            "not retain; refit with a from_formula constructor"
        )

    # ``rreg.ado:214`` sets ``est local estat_cmd ""``: robust regression offers
    # no estat subcommands.  It DOES store e(rss)/e(mss), so the sums-of-squares
    # check below would let it through, but the residuals come from an
    # iteratively reweighted fit -- not the OLS residuals ovtest is derived from.
    if str(getattr(result, "model_name", "") or "").strip().lower() == "rreg":
        raise ValueError(
            "estat ovtest is not available after rreg: rreg.ado:214 sets "
            "e(estat_cmd) to empty, so Stata offers no estat subcommands after "
            "robust regression.  The test assumes OLS residuals."
        )

    # ``xtreg_estat.ado:15-28`` permits only summarize, ic, hausman, mundlak and
    # vce; everything else is "estat <sub> not valid".  Panel results carry
    # e(rss)/e(mss), so the sums-of-squares check alone let ovtest through.
    if str(getattr(result, "model_name", "") or "").strip().lower().startswith("xtreg"):
        raise ValueError(
            "estat ovtest is not available after xtreg: xtreg_estat.ado:15-28 "
            "permits only summarize, ic, hausman, mundlak and vce and rejects "
            "everything else with 'estat <sub> not valid'."
        )

    # ``ovtest`` is an OLS specification test: it regresses the residuals on
    # powers of the fitted values and compares sums of squares.  Called after a
    # non-linear estimator it still "works" numerically -- it just performs OLS on
    # whatever ``fittedvalues`` holds, which for a logit is a probability.  On the
    # audit data that produced 1.3478 for logit against 1.3508 for OLS: two nearly
    # identical numbers, the logit one meaningless.  Require the least-squares
    # quantities explicitly.
    e = getattr(result, "e", None)
    if e is not None and not ("rss" in e and "mss" in e):
        model_name = str(getattr(result, "model_name", "this model") or "this model")
        raise ValueError(
            "estat ovtest is an OLS specification test: it compares sums of "
            "squares, and a "
            f"{model_name} result stores neither e(rss) nor e(mss).  Stata offers "
            "ovtest after regress-style fits only."
        )

    matrix_raw, raw_names = design
    matrix = np.asarray(matrix_raw, dtype=float)
    names = [str(name) for name in raw_names]

    # ``estat ovtest`` after ``regress, noconstant`` is r(301), "not appropriate
    # after regress, nocons", on EVERY path -- measured on a live StataNow 19.5
    # run, both with and without ``, rhs``:
    #
    #     . reg y x1 x2, noconstant
    #     . estat ovtest
    #     not appropriate after regress, nocons
    #     r(301);
    #
    # The ado says so in its first executable line, before it looks at any
    # option: ``ovtest.ado:7`` is ``_isfit cons anovaok``, whose ``cons`` check
    # is exactly this refusal. (For contrast, ``estat imtest`` accepts a
    # noconstant fit -- measured -- so this is not a blanket rule for the
    # ``estat`` family.)
    #
    # The default path is the dangerous one. It rescaled the fitted values and
    # returned F(3, 195) = 64.86, p = 3.9e-29 on a model Stata refuses outright:
    # a catastrophic rejection, not a near miss. `estat hettest` already carries
    # this guard; ovtest was missing it.
    if names and not any(_is_constant(name) for name in names):
        raise ValueError(
            "estat ovtest is not appropriate after a noconstant fit: Stata "
            "reports 'not appropriate after regress, nocons' (r(301)) because "
            "ovtest.ado:7 calls `_isfit cons`, which refuses a model fitted "
            "without a constant."
        )

    resid = np.asarray(result.resid, dtype=float).reshape(-1)
    nobs = resid.size
    if matrix.shape[0] != nobs:
        raise ValueError(
            f"the design has {matrix.shape[0]} rows but there are {nobs} residuals"
        )
    y = np.asarray(result.fittedvalues, dtype=float).reshape(-1) + resid

    if not rhs:
        # Default: powers of the fitted values, rescaled to [0, 1].
        fitted = np.asarray(result.fittedvalues, dtype=float).reshape(-1)
        scaled, constant = _rescale(fitted)
        if constant:
            raise ValueError(
                "estat ovtest: the fitted values are constant, so their powers "
                "are collinear with the regressors"
            )
        extra = np.column_stack([scaled**power for power in _POWERS])
        design_full = np.column_stack([matrix, extra])
        tested = list(range(matrix.shape[1], design_full.shape[1]))
        statistic, df_num, df_denom = _fit_and_test(y, design_full, tested)
        return OvTestResults(
            statistic=statistic,
            df=df_num,
            df_denom=df_denom,
            pvalue=float(stats.f.sf(statistic, df_num, df_denom)),
            # Stata names the dependent variable at the end: "Powers of fitted values of
            # consumption". Without it the line reads "Powers of fitted values", which is a
            # different sentence rather than a shortened one.
            omitted=_fitted_label(result),
        )

    # ``, rhs``: powers of each continuous regressor.
    columns: list[np.ndarray] = []
    omitted_labels: list[str] = []
    for j, name in enumerate(names):
        if _is_constant(name):
            continue
        values = matrix[:, j]
        if np.all(np.isin(values, (0.0, 1.0))):
            # Indicators are SKIPPED entirely, not re-added. Stata's ``ovtest, rhs`` leaves
            # indicator regressors out of the test set; adding them here produced a column
            # perfectly collinear with the regressor already in the design, so every dummy
            # counted as TWO extra test columns.
            #
            # Measured on grilic (n = 758):
            #   lnw s expr tenure          -> F(9, 745) = 1.70 on both sides
            #   lnw s expr tenure rns smsa -> Stata F(9, 743) = 2.03
            #                                 was   F(11, 741) = 5.21
            continue
        scaled, constant = _rescale(values)
        if constant:
            continue
        for power in _POWERS:
            columns.append(scaled**power)
            omitted_labels.append(f"{name}^{power}")

    # THE GUARD COUNTS CONTINUOUS REGRESSORS, NOT ALL OF THEM. Comparing the number of power
    # columns (3 per continuous variable) against every non-constant name made the test fire
    # whenever the design had at least three indicators -- and with factors present the names
    # INCLUDED the dummies, so `estat ovtest, rhs` raised on a perfectly ordinary model:
    #
    #     reg y x1 i.grp     Stata  F(3, 293) = 0.17   package  ValueError
    #
    # What Stata refuses is a model with NO continuous regressor at all, which is exactly
    # `ovtest.ado`'s message "powers of all explanatory variables collinear". One continuous
    # variable always contributes its three powers and is testable.
    _continuous = len(omitted_labels) // len(_POWERS)
    if _continuous == 0 or not omitted_labels:
        raise ValueError(
            "estat ovtest, rhs: powers of all explanatory variables collinear "
            "(typically because all explanatory variables are indicator variables)"
        )

    # THE AUXILIARY REGRESSION PUTS THE POWERS BEFORE THE USER'S REGRESSORS. `ovtest.ado:420`
    # is `_regress lhs zlist rhs`, and `_regress` omits any column that the earlier columns can
    # reproduce. Order therefore changes the answer, and testing the powers against the finished
    # model is wrong:
    #
    #     grilic, user adds expr2 = expr^2
    #     Stata    F(11, 741) = 1.73   drops expr2^2 among the powers, then expr2 on entering
    #     wrong    F(10, 741) = 1.27   also drops expr^2, because expr^2 is dependent on the
    #                                  finished model, which already contains expr2
    #
    # `test zlist` then tests only the powers, so the reported df counts 11 while the auxiliary
    # regression carries 17 parameters.
    #: The model's own constant is the BASE of the auxiliary design. Lifting it by
    #: POSITION would be wrong: a design whose constant is not first would then be
    #: entered twice (once as the base, once by the regressor loop) while a real
    #: regressor at column 0 was silently swallowed.
    _constant_index = next(
        (j for j, name in enumerate(names) if _is_constant(name)), None
    )
    if _constant_index is None:  # pragma: no cover - the guard above refuses this
        raise ValueError(
            "estat ovtest, rhs: the design carries no constant column, but "
            "ovtest.ado:7 refuses such a fit before it reaches this branch"
        )
    _design_columns: list[np.ndarray] = [matrix[:, [_constant_index]]]
    _tested: list[int] = []
    #: Columns `_regress` cannot identify, in the order it meets them. Stata prints one
    #: "note: <name> omitted because of collinearity." line per entry, above the table.
    _dropped_powers: list[str] = []
    _dropped_regressors: list[str] = []

    # THE OMISSION IS DECIDED OVER THE WHOLE AUXILIARY DESIGN, IN ONE PASS. ``ovtest.ado:166``
    # (the path a fit without factor variables takes) and ``:420`` both build ONE ``_regress``
    # whose columns are the powers followed by the user's regressors, so a power is judged
    # against everything before it -- not against the constant alone.
    #
    # Splitting the test into "powers against the constant" then "regressors against the
    # powers" asked the wrong question twice: a column can look independent against the
    # constant alone and only become redundant once its neighbours are in the basis.
    #
    # A NOTE ON WHAT THIS DOES *NOT* FIX.  On a Mincer fit (``lnwage ~ educ exper exper2``
    # with ``exper2 = exper^2``, n = 500) this implementation drops ``exper2`` and
    # ``exper2^2`` and reports ``F(8, 489) = 3547.92``.  Stata's DEFAULT instead drops
    # ``exper^2`` and ``exper2^2`` and reports ``F(7, 489) = 0.51``.  Running Stata with its
    # internal column reordering turned off (``set tol r 0``) reproduces THIS output exactly,
    # ``F(8, 489) = 3547.92``, which is what pins the difference down: the gap is Stata's
    # pre-sweep reordering (see docs and options.md), not the omission rule below.
    _regressor_columns = [
        matrix[:, j] for j in range(matrix.shape[1]) if j != _constant_index
    ]
    _regressor_names = [
        str(names[j]) for j in range(matrix.shape[1]) if j != _constant_index
    ]
    _dependent = _span_dependent(
        _design_columns[0], list(columns) + _regressor_columns
    )
    _n_powers = len(columns)
    for _position, (_label, _column) in enumerate(zip(omitted_labels, columns)):
        if _position in _dependent:
            _dropped_powers.append(_label)
            continue
        _tested.append(len(_design_columns))
        _design_columns.append(_column[:, None])
    for _position, _column in enumerate(_regressor_columns):
        if (_n_powers + _position) in _dependent:
            _dropped_regressors.append(_regressor_names[_position])
            continue
        _design_columns.append(_column[:, None])
    # STATA LISTS THE USER'S REGRESSORS BEFORE THE POWERS in its notes, even though the powers
    # are what enter the model first. `ovtest.ado:310,373` builds `ckdrp` from `e(b)`'s column
    # order, so `expr2` precedes the generated `expr2^2`; the loop at 431 then prints them in
    # that order. Measured on grilic:
    #
    #     note: expr2 omitted because of collinearity.
    #     note: expr2^2 omitted because of collinearity.
    _dropped = _dropped_regressors + _dropped_powers

    if not _tested:
        raise ValueError(
            "estat ovtest, rhs: powers of all explanatory variables collinear "
            "(typically because all explanatory variables are indicator variables)"
        )
    design_full = np.column_stack(_design_columns)
    statistic, df_num, df_denom = _fit_and_test(y, design_full, _tested)
    return OvTestResults(
        statistic=statistic,
        df=df_num,
        df_denom=df_denom,
        pvalue=float(stats.f.sf(statistic, df_num, df_denom)),
        omitted="independent variables",
        dropped=_dropped,
        # A tie in the auxiliary design means df depends on column order, which Stata resolves
        # with an internal reordering that is documented as able to vary run to run.
        ambiguous=_has_exact_tie(list(columns) + _regressor_columns),
    )
