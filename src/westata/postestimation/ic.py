"""Information criteria: Stata's ``estat ic``.

The four criteria and their exact formulas come from ``estimates.ado``
(StataNow 19.5, lines 985-1002), which is the implementation behind ``estat ic``:

.. code-block:: stata

    // AIC  = -2*ll + 2*df
    matrix `S'[`is',5] = -2*`S'[`is',3] + 2*`S'[`is',4]

    // BIC  = -2*ll + log(N)*df
    matrix `S'[`is',6] = -2*`S'[`is',3] + log(`S'[`is',1])*`S'[`is',4]

    // AICC = -2*ll + 2*df*(N / (N - df - 1))
    matrix `S'[`is',7] = -2*`S'[`is',3] + 2 * `S'[`is',4] * ///
            (`S'[`is',1] / (`S'[`is',1] - `S'[`is',4] - 1))

    // CAIC = -2*ll + df * (log(N) + 1)
    matrix `S'[`is',8] = -2 *`S'[`is',3] + `S'[`is',4] * ///
                 (log(`S'[`is',1]) + 1)

Two details decide whether the numbers match:

* **AICc is written ``-2ll + 2·df·N/(N-df-1)``**, not the textbook
  ``AIC + 2df(df+1)/(N-df-1)``.  The two are algebraically equal
  (``2df·N/(N-df-1) = 2df + 2df(df+1)/(N-df-1)``), so either form is fine for the
  value -- but transcribing the ado keeps the derivation honest.
* **``df`` defaults to ``rank(V)``**, the rank of the coefficient covariance
  matrix, not the coefficient count.  Those coincide for a full-rank design and
  differ when the model is over-parameterised.  ``estimates.ado:955-978`` gives
  the precedence ``df(#)`` > ``e(df_ic)`` > ``rank(V)``.

``N`` is ``e(N)``, unless the model records ``e(N_ic)``, which
``ic_note.sthlp`` documents as the case count for choice models.  Both are
supported here.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

__all__ = ["IcResults", "estat_ic"]


class IcResults:
    """The ``estat ic`` table.

    Attributes
    ----------
    n, ll_null, ll_model, df:
        The first four columns, matching Stata's ``r(S)`` layout
        ``(N, ll(null), ll(model), df, ...)``.
    aic, bic, aicc, caic:
        The four information criteria.
    """

    __slots__ = (
        "n",
        "ll_null",
        "ll_model",
        "df",
        "aic",
        "bic",
        "aicc",
        "caic",
        "model",
        "mode",
    )

    def __init__(
        self,
        *,
        n: float,
        ll_null: float,
        ll_model: float,
        df: float,
        aic: float,
        bic: float,
        aicc: float,
        caic: float,
        model: str = "",
        mode: str = "default",
    ) -> None:
        self.n = float(n)
        self.ll_null = float(ll_null)
        self.ll_model = float(ll_model)
        self.df = float(df)
        self.aic = float(aic)
        self.bic = float(bic)
        self.aicc = float(aicc)
        self.caic = float(caic)
        #: The command name Stata prints in the ``Model`` column.  Empty when the
        #: result was built without one; the table then shows ``.`` as before.
        self.model = str(model or "")
        #: Which ``estat ic`` table to print: ``"default"`` (AIC/BIC), ``"aiccorrected"`` (AICc/BIC),
        #: ``"aicconsistent"`` (CAIC/BIC) or ``"all"`` (the four-column summary with a legend).
        self.mode = str(mode or "default")

    def __repr__(self) -> str:
        return (
            f"<IcResults N={self.n:g} df={self.df:g} "
            f"AIC={self.aic:.4f} BIC={self.bic:.4f}>"
        )

    def __str__(self) -> str:
        return self.render()

    def render(self) -> str:
        """Reproduce ``estat ic`` exactly.

        Measured against a live ``estat ic`` after ``reg consumption temp price income``::

            Akaike's information criterion and Bayesian information criterion

            -----------------------------------------------------------------------------
                   Model |          N   ll(null)  ll(model)      df        AIC        BIC
            -------------+---------------------------------------------------------------
                       . |         30   39.57876   58.61944       4  -109.2389  -103.6341
            -----------------------------------------------------------------------------
            Note: BIC uses N = number of observations. See [R] IC note.

        Three things were wrong before:

        * the table carried AICc and CAIC columns that ``estat ic`` does not print;
        * the row was labelled with the command (``regress``) where Stata prints a dot;
        * the title line and the note wording differed.

        ``aicc``/``caic`` remain available as attributes -- they are useful numbers, they
        are simply not part of this table.
        """

        title = "Akaike's information criterion and Bayesian information criterion"
        header = (
            f"{'Model':>12} |{'N':>11}{'ll(null)':>11}{'ll(model)':>11}"
            f"{'df':>8}{'AIC':>11}{'BIC':>11}"
        )
        rule = "-" * 13 + "+" + "-" * 63

        def _cell(value: float, width: int, decimals: int) -> str:
            """``.`` for a missing statistic, never ``nan``.

            ``var`` does not store ``e(ll_0)``, so ``ll(null)`` is genuinely absent and
            Stata prints ``.`` there.
            """

            if not np.isfinite(value):
                return ".".rjust(width)
            return f"{value:.{decimals}f}".rjust(width)


        def _sig_cell(value: float, width: int) -> str:
            """AIC and BIC at SEVEN SIGNIFICANT FIGURES, which is what Stata prints.

            Measured from `estat ic` after `var y1 y2, lags(1/2)`:

                AIC 1135.397    BIC 1168.28

            Four decimals would give 1135.3972 and 1168.2751 -- one character wider and a different
            rounding. The log-likelihood cells beside them keep their four decimals, so this is a
            per-column rule rather than a table-wide one.
            """

            if not np.isfinite(value):
                return ".".rjust(width)
            return f"{float(value):.7g}".rjust(width)

        row = (
            f"{'.':>12} |{self.n:>11,.0f}"
            # SEVEN SIGNIFICANT FIGURES, not a fixed decimal count. Four decimals matched the one
            # capture this table was built from -- where every log-likelihood happened to sit near
            # -400 -- and failed elsewhere:
            #
            #     -70.47869   Stata prints all five decimals; four gave -70.4787
            #     -1085.254   Stata prints three; four gave -1085.2540
            #     -399.1048   the two coincide, which is why one sample looked right
            #
            # Seven significant figures reproduces all of them, and matches the information-criteria
            # columns beside it.
            f"{_sig_cell(self.ll_null, 11)}{_sig_cell(self.ll_model, 11)}"
            f"{self.df:>8.0f}"
            f"{_sig_cell(self.aic, 11)}{_sig_cell(self.bic, 11)}"
        )
        note = "Note: BIC uses N = number of observations. See [R] IC note."
        # Captured byte-exactly from a live `estat ic` on grilic in round 191. SIX lines, and
        # the raw output STARTS WITH A NEWLINE:
        #
        #   (blank)
        #   Akaike's information criterion and Bayesian information criterion
        #   (blank)
        #   ----------------------------------------------------------------------
        #          Model |          N   ll(null)  ll(model)      df        AIC       BIC
        #   -------------+--------------------------------------------------------
        #              . |        758  -433.4714  -287.9592       4   583.9184  602.4412
        #   ----------------------------------------------------------------------
        #   Note: BIC uses N = number of observations. See [R] IC note.
        #
        # The comment this replaces claimed "FOUR lines, no rules" and called itself byte-exact.
        # It was not: an earlier round had removed the rules because a previous version wrapped
        # them wrongly, and that removal was recorded as a finding. Both versions were wrong --
        # the LIVE OUTPUT HAS BOTH the blank lines and the three rules.
        # Every content line is 77 wide, INCLUDING the rules (measured in round 191; the earlier
        # "no rules" version and my first attempt at 70 both got this wrong).
        if self.mode in ("aiccorrected", "aicconsistent"):
            # THESE TWO PRINT A DIFFERENT TABLE, not the same one with a swapped column. MEASURED on StataNow 19.5
            # (`regress y x1 x2`, n = 200):
            #
            #   estat ic, aiccorrected
            #   Corrected Akaike's information criterion and Bayesian information criterion
            #   ---
            #        Model |          N   ll(null)  ll(model)      df       AICc        BIC
            #            . |        200   -297.998  -269.3832       3   544.8889   554.6614
            #   Note: AICc and BIC use N = number of observations. See [R] IC note.
            #
            # The criterion columns are NARROWER (the label moved to the title) and the note names whichever
            # criterion is shown.
            criterion = "AICc" if self.mode == "aiccorrected" else "CAIC"
            value = self.aicc if self.mode == "aiccorrected" else self.caic
            word = "Corrected" if self.mode == "aiccorrected" else "Consistent"
            title = (
                f"{word} Akaike's information criterion and Bayesian information criterion"
            )
            header = (
                f"{'Model':>12} |{'N':>11}{'ll(null)':>11}{'ll(model)':>11}"
                f"{'df':>8}{criterion:>11}{'BIC':>11}"
            )
            inner = "-" * 63 if self.mode == "aiccorrected" else "-" * 61
            rule = "-" * 77
            split = "-" * 13 + "+" + ("-" * len(header) if False else "-" * 63)
            row = (
                f"{'.':>12} |{self.n:>11,.0f}"
                f"{_sig_cell(self.ll_null, 11)}{_sig_cell(self.ll_model, 11)}"
                f"{self.df:>8.0f}"
                f"{_sig_cell(value, 11)}{_sig_cell(self.bic, 11)}"
            )
            note = (
                f"Note: {criterion} and BIC use N = number of observations. "
                "See [R] IC note."
            )
            return chr(10).join(["", title, "", rule, header, split, row, rule, note])
        if self.mode == "all":
            # `estat ic, all` prints ALL FOUR criteria in one wide table, followed by a legend block.
            # MEASURED on StataNow 19.5:
            #
            #   --------------------------------------------------------------------
            #          Model |          AIC          BIC          AICc          CAIC
            #   -------------+------------------------------------------------------
            #              . |     544.7665     554.6614      544.8889      557.6614
            #   --------------------------------------------------------------------
            #   Legend: AIC is Akaike's information criterion.
            #           BIC is Bayesian information criterion.
            #           AICc is corrected Akaike's information criterion.
            #           CAIC is consistent Akaike's information criterion.
            header = (
                f"{'Model':>12} |{'AIC':>13}{'BIC':>13}{'AICc':>13}{'CAIC':>13}"
            )
            rule = "-" * 68
            split = "-" * 13 + "+" + "-" * 54
            row = (
                f"{'.':>12} |{_sig_cell(self.aic, 13)}{_sig_cell(self.bic, 13)}"
                f"{_sig_cell(self.aicc, 13)}{_sig_cell(self.caic, 13)}"
            )
            legend = [
                "Legend: AIC is Akaike's information criterion.",
                "        BIC is Bayesian information criterion.",
                "        AICc is corrected Akaike's information criterion.",
                "        CAIC is consistent Akaike's information criterion.",
            ]
            pre_note = [
                "Note: BIC, AICc, and CAIC use N = number of observations.",
                "      See [R] IC note.",
            ]
            return chr(10).join(
                ["", *pre_note, "", rule, header, split, row, rule, *legend]
            )
        rule = "-" * 77
        split = "-" * 13 + "+" + "-" * 63
        return chr(10).join(["", title, "", rule, header, split, row, rule, note])

    def to_frame(self) -> pd.DataFrame:
        """The single row as a DataFrame with Stata's column names."""

        return pd.DataFrame(
            [
                {
                    "N": self.n,
                    "ll(null)": self.ll_null,
                    "ll(model)": self.ll_model,
                    "df": self.df,
                    "AIC": self.aic,
                    "BIC": self.bic,
                    "AICc": self.aicc,
                    "CAIC": self.caic,
                }
            ]
        )

    def to_dict(self) -> dict[str, float]:
        """Stata's ``r()`` values: the ``S`` row plus the named criteria."""

        return {
            "N": self.n,
            "ll_0": self.ll_null,
            "ll": self.ll_model,
            "df": self.df,
            "aic": self.aic,
            "bic": self.bic,
            "aicc": self.aicc,
            "caic": self.caic,
        }


def _resolve_n(result: Any, n: float | None) -> float:
    """``e(N)``, or ``e(N_ic)`` when the model records it (ic_note.sthlp)."""

    if n is not None:
        return float(n)
    e = getattr(result, "e", {})
    for key in ("N_ic", "N"):
        try:
            value = e[key]
        except (KeyError, TypeError):
            continue
        number = float(value)
        if np.isfinite(number) and number > 0:
            return number
    raise ValueError(
        "estat ic needs a sample size: the result records neither e(N_ic) nor "
        "e(N); pass n= explicitly"
    )


def _resolve_df(result: Any, df: float | None) -> float:
    """``df(#)`` > ``e(df_ic)`` > ``rank(V)`` (estimates.ado:955-978)."""

    if df is not None:
        return float(df)
    e = getattr(result, "e", {})
    try:
        recorded = e["df_ic"]
    except (KeyError, TypeError):
        recorded = None
    if recorded is not None:
        number = float(recorded)
        if np.isfinite(number):
            return number
    # `cov_params` IS A METHOD ON StataResults AND A PROPERTY ON VARResults, so calling it
    # unconditionally raised "'numpy.ndarray' object is not callable" for a VAR -- which is how this
    # was found. Accept both shapes rather than assuming one.
    # AN ABSORBED FIT COUNTS THE CONSTANT, which the covariance matrix cannot show: reg y x,
    # absorb(id) reports e(rank) = 2 for one regressor while its covariance is 1x1. Measured on a
    # 200-row panel:
    #
    #     Stata   '           . |        200  -353.9896  -352.0299       2   ...'
    #     package '           . |        200   -761.417  -352.0299       1   ...'
    #
    # so for these fits the df column is df_m + 1 rather than the rank of V.
    _absorbed = getattr(result, "absorbed", None)
    _df_m = None
    try:
        _df_m = float(e["df_m"])
    except (KeyError, TypeError):
        _df_m = None
    if _absorbed is not None and _df_m is not None and np.isfinite(_df_m):
        return _df_m + 1.0

    _cov = getattr(result, "cov_params", None)
    if _cov is None:
        raise ValueError("estat ic needs the coefficient covariance matrix")
    covariance = np.asarray(_cov() if callable(_cov) else _cov, dtype=float)
    if covariance.ndim != 2 or covariance.size == 0:
        raise ValueError("estat ic needs the coefficient covariance matrix")
    return float(np.linalg.matrix_rank(covariance))


def _ic_mode(*, aiccorrected: bool, aicconsistent: bool, all: bool) -> str:
    """Resolve the three display switches to one table mode.

    ``estat_ic.sthlp:76``: "Only one of ``aiccorrected``, ``aicconsistent``, or ``all`` is allowed", so a request for
    two is a caller error rather than a precedence question.
    """

    requested = [
        name
        for name, given in (
            ("aiccorrected", aiccorrected),
            ("aicconsistent", aicconsistent),
            ("all", all),
        )
        if given
    ]
    if len(requested) > 1:
        raise ValueError(
            "estat ic: only one of aiccorrected, aicconsistent or all is allowed; "
            f"got {', '.join(requested)}"
        )
    return requested[0] if requested else "default"


def estat_ic(
    result: Any,
    *,
    n: float | None = None,
    df: float | None = None,
    aiccorrected: bool = False,
    aicconsistent: bool = False,
    all: bool = False,
) -> IcResults:
    """Stata's ``estat ic`` for one fitted model.

    Parameters
    ----------
    result:
        A fitted result carrying ``e(ll)`` (and optionally ``e(ll_0)``).
    n:
        Override ``N`` used by BIC/AICc/CAIC (Stata's ``n(#)``).
    df:
        Override the degrees-of-freedom count used by all four criteria
        (Stata's ``df(#)``).

    Raises
    ------
    ValueError
        When the model has no log-likelihood (a criterion cannot be built for a
        fit that is not maximum likelihood), or ``N``/``df`` cannot be resolved.
    """

    e = getattr(result, "e", {})
    try:
        ll_model = float(e["ll"])
    except (KeyError, TypeError) as exc:
        raise ValueError(
            "estat ic needs a log-likelihood (e(ll)); this result has none, so "
            "no information criterion is defined for it"
        ) from exc
    if not np.isfinite(ll_model):
        raise ValueError(
            "estat ic needs a finite log-likelihood (e(ll)); this result's is "
            f"{ll_model}"
        )

    try:
        ll_null = float(e["ll_0"])
    except (KeyError, TypeError):
        ll_null = float("nan")
    if not np.isfinite(ll_null):
        ll_null = float("nan")

    sample = _resolve_n(result, n)
    parameters = _resolve_df(result, df)

    # The four formulas, verbatim from estimates.ado:985-1002.
    aic = -2.0 * ll_model + 2.0 * parameters
    bic = -2.0 * ll_model + np.log(sample) * parameters
    denominator = sample - parameters - 1.0
    aicc = (
        -2.0 * ll_model + 2.0 * parameters * (sample / denominator)
        if denominator > 0.0
        else float("nan")
    )
    caic = -2.0 * ll_model + parameters * (np.log(sample) + 1.0)

    return IcResults(
        n=sample,
        ll_null=ll_null,
        ll_model=ll_model,
        df=parameters,
        aic=float(aic),
        bic=float(bic),
        aicc=float(aicc),
        caic=float(caic),
        # ``e(cmd)`` is the command name Stata prints in the Model column.  The
        # container synthesises it from ``model_name`` when the estimator did not
        # record it, so this reads the same value a Stata user would see.
        model=str((getattr(result, "e", {}) or {}).get("cmd") or ""),
        mode=_ic_mode(aiccorrected=aiccorrected, aicconsistent=aicconsistent, all=all),
    )
