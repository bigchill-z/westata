"""Overidentification tests: Stata's ``estat overid``.

Transcribed from ``ivregress_estat.ado``'s ``OverID2sls`` program (StataNow
19.5).  The homoskedastic branch is short:

.. code-block:: stata

    sca `eqnrss' = e(rss)                       // main-equation RSS
    qui predict double `resids' if `touse', residual
    qui _regress `resids' `allinst' if `touse' `wt', `constant'
    scalar `sargan'  = e(N) * (1 - e(rss)/`eqnrss')
    scalar `basmann' = `sargan' * (e(N)-`k') / (e(N) - `sargan')

    // Wooldridge's score test: with homoskedastic errors it IS Sargan's
    if "`vcetype'" == "" {
        sca `score' = `sargan'
    }

So the Sargan statistic is ``N * (1 - rss_aux/rss_main)``, where ``rss_aux`` is
the residual sum of squares from regressing the IV residuals on **all**
instruments (included exogenous plus excluded instruments).  Two details decide
whether the number is right:

* the auxiliary regression includes the constant when the model has one;
* the ratio is ``rss_aux/rss_main`` -- dividing by the *auxiliary* RSS instead
  gives a statistic with no distribution.

The degrees of freedom are the number of overidentifying restrictions,
``#excluded instruments - #endogenous regressors``.

``estat overid`` is refused after a robust/clustered VCE: ``OverID2sls`` sets
both statistics missing when ``e(vcetype)`` is Robust or HAC, and the robust
route is the Wooldridge score test, which the ado only implements for non-cluster
VCEs.  Rather than report a statistic of a different kind under the same name,
the westata version raises.

For GMM the analogous test is Hansen's J, which ``ivregress`` already stores as
``e(J)`` (``ivregress_estat.ado:428-436``); :func:`estat_overid` returns it for
that estimator instead of Sargan, because Sargan assumes homoskedasticity and J
does not.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import stats

from westata.postestimation import vce_labels

from westata.postestimation.vce_labels import is_robust
from westata.postestimation.names import is_constant_name, require_iv_structure

#: The constant-name test lives in `names.py` (R6.1).  It used to be redefined in
#: eleven modules with four subtly different spellings, one of which could never match.
_is_constant = is_constant_name

__all__ = ["OverIdResults", "estat_overid"]




class OverIdResults:
    """Stata's overidentification test (``estat overid``).

    Returned by :func:`estat_overid`. The fields mirror Stata's ``r(chi2)``/
    ``r(df)``/``r(p)`` and the Basmann scalars.

    Attributes
    ----------
    statistic : float
        The reported chi-square statistic: Sargan's statistic (2SLS/LIML) or
        Hansen's J (GMM). This is a computed value, not a categorical field;
        there is no named constant. Enum source: n/a (computed chi-square
        statistic, validated inline in overid).
    df : float
        Degrees of freedom: the number of overidentifying restrictions.
    pvalue : float
        Upper-tail probability of the chi-square statistic.
    basmann : float or None
        Basmann's finite-sample variant, ``Sargan*(N-k)/(N-Sargan)``. ``None``
        for GMM, where Hansen's J is reported instead.
    basmann_pvalue : float or None
        Upper-tail p-value of Basmann's statistic; ``None`` for GMM.
    test : str
        ``"Sargan"`` (2SLS/LIML) or ``"Hansen J"`` (GMM).

    See Also
    --------
    estat_overid : Compute this result.

    Notes
    -----
    Corresponds to Stata's ``estat overid`` (``ivregress_estat.ado``'s
    ``OverID2sls``). The rendered table follows captured StataNow 19.5 output;
    no claim of an unmeasured numeric match is made.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_overid(iv_fit)   # Stata: estat overid
        res.statistic, res.pvalue
    """

    __slots__ = (
        "statistic",
        "df",
        "pvalue",
        "basmann",
        "basmann_pvalue",
        "test",
    )

    def __init__(
        self,
        *,
        statistic: float,
        df: float,
        pvalue: float,
        test: str,
        basmann: float | None = None,
        basmann_pvalue: float | None = None,
    ) -> None:
        self.statistic = float(statistic)
        self.df = float(df)
        self.pvalue = float(pvalue)
        self.test = str(test)
        self.basmann = None if basmann is None else float(basmann)
        self.basmann_pvalue = (
            None if basmann_pvalue is None else float(basmann_pvalue)
        )

    def __repr__(self) -> str:
        return (
            f"<OverIdResults {self.test} chi2({self.df:g})={self.statistic:.4f} "
            f"p={self.pvalue:.4f}>"
        )

    def __str__(self) -> str:
        """Reproduce ``estat overid`` exactly::

            Tests of overidentifying restrictions:
            Sargan (score) chi2(1) =  1.20073  (p = 0.2732)
            Basmann chi2(1)        =   1.1923  (p = 0.2749)

        Two formats were wrong before: the statistic and its p-value were on SEPARATE
        lines, where Stata puts "  (p = x.xxxx)" on the same line, and the Sargan row was
        labelled without the "(score)" qualifier Stata prints.
        """

        # The statistic is printed with SIX SIGNIFICANT DIGITS, not six decimals, and with the
        # leading zero dropped below 1. Four fits measured on one dataset settle it:
        #
        #   14.5335   <- chi2(1) = 14.533466     six SIG FIGS = four decimals
        #   11.818    <- chi2(1) = 11.8180       six sig figs = THREE decimals
        #   .028687   <- chi2(1) = 0.028687      six sig figs, leading zero dropped
        #   14.5004   <- chi2(2) = 14.5004
        #
        # The previous code used "%.6f", which prints 14.533466 and 0.028687 -- wrong on both
        # counts, and its own comment recorded ".779145" as if the format were fixed-width.
        def _statistic(value: float) -> str:
            text = f"{float(value):.6g}"
            if text.startswith("0."):
                text = text[1:]
            elif text.startswith("-0."):
                text = "-" + text[2:]
            return text

        # THE STATISTIC IS RIGHT-ALIGNED TO COLUMN 34, so the gap after "=" varies with its width.
        # Measured on three rows from two samples:
        #
        #     '  Sargan (score) chi2(1) =  1.20073  (p = 0.2732)'    value 28..34
        #     '  Basmann chi2(1)        =   1.1923  (p = 0.2749)'    value 29..34
        #     '  Basmann chi2(1)        =   .14737  (p = 0.7011)'    value 29..34
        #
        # A fixed two spaces after "=" gave ' .14737' where Stata prints '  .14737', which is why the
        # discrepancy only appeared on a sample whose Basmann statistic fell below one.
        def _row(label_text: str, statistic: float, pvalue: float) -> str:
            head = f"  {label_text + ' chi2(' + f'{self.df:g}' + ')':<22} ="
            body = _statistic(statistic)
            gap = " " * max(1, 34 - len(head) - len(body) + 1)
            return f"{head}{gap}{body}  (p = {pvalue:.4f})"

        label = "Sargan (score)" if self.test == "Sargan" else self.test
        sargan_row = _row(label, self.statistic, self.pvalue)
        # Stata indents the heading by TWO spaces -- '  Tests of overidentifying restrictions:'
        # -- while the statistic rows below keep the same two-space indent. Measured in round 171;
        # omitting it made every line-by-line comparison fail on this row alone.
        # A BLANK line also separates the heading from the first statistic, measured on a live
        # `ivregress 2sls lnw expr tenure (s = rns mrt)` then `estat overid`:
        #
        #   (blank)
        #     Tests of overidentifying restrictions:
        #   (blank)
        #     Sargan (score) chi2(1) =  2.13271  (p = 0.1442)
        lines = ["", "  Tests of overidentifying restrictions:", "", sargan_row]
        if self.basmann is not None:
            basmann_row = _row("Basmann", self.basmann, self.basmann_pvalue)
            lines.append(basmann_row)
        return chr(10).join(lines)

    def to_dict(self) -> dict[str, float]:
        """The ``r()`` scalars Stata returns."""

        if self.test == "Hansen J":
            return {"HansenJ": self.statistic, "p_HansenJ": self.pvalue}
        if self.test == "Wooldridge score":
            # ``OverID2sls`` returns e(score) under a robust/HAC VCE.
            return {"score": self.statistic, "p_score": self.pvalue}
        payload = {"sargan": self.statistic, "p_sargan": self.pvalue}
        if self.basmann is not None:
            payload["basmann"] = self.basmann
            payload["p_basmann"] = float(self.basmann_pvalue)
        return payload


def _require_iv(result: Any) -> dict[str, Any]:
    """Delegate to the shared check (R6.1); see names.require_iv_structure."""

    return require_iv_structure(result, 'estat overid')


def _instrument_names(structure: dict[str, Any]) -> list[str]:
    return [
        str(name) for name in structure.get("instrument_names", [])
    ]


def _wooldridge_score(
    structure: dict[str, Any], resid: np.ndarray, lags: int = 0
) -> float:
    """Wooldridge's score statistic for the overidentifying restrictions.

    Transcribed from ``ivregress_estat.ado:184-260``.  With ``resids`` the IV
    residuals:

    1. project each endogenous regressor on **all** instruments (``allinst`` =
       included exogenous + excluded instruments) and keep the fitted values
       ``endoghat``;
    2. for each excluded instrument, regress it on ``endoghat`` plus the
       included exogenous regressors, take the residual ``r_j``, and form
       ``khat_j = r_j * resids``;
    3. regress a vector of ones on ``khat`` **without a constant**; the statistic
       is ``N - rss``.

    With HAC and ``lags > 0`` the ado prewhitens the ``khat`` series by
    regressing them on their own lags (``mvreg khat = L(1/lags).khat, nocons``)
    and keeps the residuals before step 3.  ``lags == 0`` (and every robust
    VCE) skips that.

    The number of ``khat`` columns used is exactly the number of overidentifying
    restrictions; the ado stops after ``noverid`` instruments because "which Q
    excluded exog. vars is irrelevant -- statistic is the same"
    (``ivregress_estat.ado:199-201``).
    """

    instruments = np.asarray(structure["instruments"], dtype=float)
    endog = np.asarray(structure["endog"], dtype=float)
    exog = np.asarray(structure["exog"], dtype=float)
    exog_names = list(structure["exog_names"])

    n = resid.size
    has_constant = any(_is_constant(name) for name in exog_names)
    included = [j for j, name in enumerate(exog_names) if not _is_constant(name)]

    def _allinstruments() -> np.ndarray:
        parts = []
        if has_constant:
            parts.append(np.ones(n))
        if included:
            parts.append(exog[:, included])
        parts.append(instruments)
        return np.column_stack(parts)

    all_inst = _allinstruments()

    # 1. endoghat: each endogenous regressor projected on all instruments.
    endoghat = np.empty((n, endog.shape[1]))
    for column in range(endog.shape[1]):
        beta, *_ = np.linalg.lstsq(all_inst, endog[:, column], rcond=None)
        endoghat[:, column] = all_inst @ beta

    # 2. khat_j = residual of (excluded instrument j on endoghat + included
    #    exogenous) times the IV residual.
    restrictions = instruments.shape[1] - endog.shape[1]
    conditioning_parts = [endoghat]
    if has_constant:
        conditioning_parts.insert(0, np.ones(n))
    if included:
        conditioning_parts.append(exog[:, included])
    conditioning = np.column_stack(conditioning_parts)

    khat_columns: list[np.ndarray] = []
    for column in range(instruments.shape[1]):
        if len(khat_columns) >= restrictions:
            break
        beta, *_ = np.linalg.lstsq(
            conditioning, instruments[:, column], rcond=None
        )
        residual = instruments[:, column] - conditioning @ beta
        khat_columns.append(residual * resid)
    khat = np.column_stack(khat_columns)

    # 3. Prewhitening for HAC with lags > 0.
    if lags > 0:
        # ``mvreg khat = L(1/lags).khat, nocons`` drops the first ``lags``
        # observations, because those rows have no lagged values.  The sample
        # used by step 3 is therefore N - lags, not N -- and the earlier version
        # of this code padded with zeros instead, which is structurally wrong:
        # a zero row is not a zero residual, it is a row where no regression
        # happened.  On a 120-row probe that inflated the statistic by 4.0%
        # (0.63700 vs 0.61223) while still looking like a plausible number.
        rows = khat.shape[0] - lags
        if rows <= 0:  # pragma: no cover - too short to prewhiten
            return float("nan")
        lagged = np.column_stack(
            [khat[lags - 1 - lag : khat.shape[0] - 1 - lag] for lag in range(lags)]
        )
        target = khat[lags:]
        prewhitened = np.empty_like(target)
        # ``mvreg`` fits every equation on the same regressor matrix; with
        # ``nocons`` and no cross-equation restriction that is exactly one OLS
        # per column on the SAME rows.
        for column in range(khat.shape[1]):
            beta, *_ = np.linalg.lstsq(lagged, target[:, column], rcond=None)
            prewhitened[:, column] = target[:, column] - lagged @ beta
        khat = prewhitened

    # Regress ones on khat WITHOUT a constant: score = N - rss.
    # ``e(N)`` here is the sample the step-3 regression uses.
    ones = np.ones(khat.shape[0])
    beta, *_ = np.linalg.lstsq(khat, ones, rcond=None)
    residual = ones - khat @ beta
    rss = float(residual @ residual)
    return float(khat.shape[0] - rss)


def estat_overid(
    result: Any,
    *,
    lags: int | None = None,
    forcenonrobust: bool = False,
    forceweights: bool = False,
) -> OverIdResults:
    """Stata's ``estat overid``.

    Parameters
    ----------
    result : fitted IV result
        A fitted 2SLS/LIML/GMM result carrying its residuals and structure.
    lags : int, optional
        HAC truncation for the prewhitening step. Stata's ``OverID2sls``
        (``ivregress_estat.ado:84-95``) defaults this to **1** for a HAC VCE and
        rejects a negative value; ``lags()`` is only meaningful with HAC, which
        the ado enforces with "lags() only valid with models with HAC VCEs".
        ``None`` selects Stata's default: 1 under HAC, 0 otherwise.
    forcenonrobust : bool, default=False
        Stata's ``forcenonrobust`` option
        (``ivregress_postestimation.sthlp:443-451``): perform the Sargan and
        Basmann tests after 2SLS or LIML even though a robust VCE was used. Both
        assume independent, identically distributed normal errors, which is why
        a robust VCE replaces them with Wooldridge's score test by default.
    forceweights : bool, default=False
        Compute the Sargan/score statistic after a weighted (e.g. pweighted)
        fit. Stata refuses a weighted fit by default; measured on StataNow 19.5,
        plain ``estat overid`` after ``[pw=wt]`` fails with "not available after
        estimation with pweight" while ``estat overid, forceweights`` reports
        ``Score chi2(1) = .144342 (p = 0.7040)``.

    Returns
    -------
    OverIdResults
        Carries ``statistic``, ``df`` and ``pvalue`` (the ``r(chi2)``/``r(df)``/
        ``r(p)`` scalars), ``basmann``/``basmann_pvalue`` (finite-sample variant;
        ``None`` for GMM) and ``test`` (``"Sargan"`` or ``"Hansen J"``).

    Raises
    ------
    NotImplementedError
        For a non-IV result.
    ValueError
        When the model is exactly identified, when the VCE is clustered
        (``ivregress_estat.ado:290-296`` offers no test there), when ``lags`` is
        negative, when ``lags`` is given for a non-HAC VCE, or when the fit is
        weighted without ``forceweights``.

    See Also
    --------
    OverIdResults : The returned result.

    Notes
    -----
    Mirrors Stata's ``estat overid`` (``ivregress_estat.ado`` and ``ovtest.ado``).
    Case-specific values (including the ``forceweights`` example above) were
    measured against captured StataNow 19.5 output; no claim of an unmeasured
    numeric match is made.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_overid(iv_fit)   # Stata: estat overid
        res.statistic, res.pvalue
    """

    # ``estat overid`` REFUSES A WEIGHTED FIT UNLESS ``forceweights`` IS GIVEN. MEASURED on StataNow 19.5:
    # after `ivregress 2sls ... [pw=wt]`, plain `estat overid` fails with "not available after estimation with
    # pweight", while `estat overid, forceweights` reports "Score chi2(1) = .144342 (p = 0.7040)".
    #
    # The reason the guard exists is that the Sargan/Basmann statistics assume i.i.d. errors, which a sampling
    # weight contradicts; the score test survives because it is built from the weighted moment condition.
    _weighted = getattr(result, "freq_weights", None) is not None or bool(
        (getattr(result, "e", None) or {}).get("wtype")
    )
    if _weighted and not forceweights:
        raise ValueError(
            "estat overid is not available after estimation with weights; Stata's message is "
            "'not available after estimation with pweight'. The Sargan and Basmann statistics assume "
            "i.i.d. errors, which a weighted fit contradicts. Pass forceweights=True to compute the "
            "score test anyway."
        )
    structure = _require_iv(result)
    model_name = str(getattr(result, "model_name", "")).strip().lower()

    instruments = np.asarray(structure["instruments"], dtype=float)
    endog = np.asarray(structure["endog"], dtype=float)
    exog = np.asarray(structure["exog"], dtype=float)
    exog_names = list(structure["exog_names"])

    n_instruments = instruments.shape[1]
    n_endog = endog.shape[1]
    restrictions = n_instruments - n_endog

    if restrictions <= 0:
        raise ValueError(
            "estat overid: the model is exactly identified -- "
            f"{n_instruments} excluded instrument(s) for {n_endog} endogenous "
            "regressor(s) leaves no overidentifying restriction to test"
        )

    # GMM reports Hansen's J, which the estimator already stores.
    if "gmm" in model_name:
        try:
            j_stat = float(result.e["J"])
        except (KeyError, TypeError) as exc:
            raise ValueError(
                "estat overid: this GMM result records no e(J), so Hansen's J "
                "cannot be reported"
            ) from exc
        return OverIdResults(
            statistic=j_stat,
            df=float(restrictions),
            pvalue=float(stats.chi2.sf(j_stat, restrictions)),
            test="Hansen J",
        )

    cov_type = str(getattr(result, "cov_type", "nonrobust")).strip().lower()
    resid = np.asarray(result.resid, dtype=float).reshape(-1)
    is_clustered = vce_labels.is_clustered(cov_type)
    is_hac = vce_labels.is_hac(cov_type)
    robust = is_robust(cov_type)
    is_liml = "liml" in model_name

    if (
        is_liml
        and (robust or is_hac or is_clustered)
        and lags is None
        and not forcenonrobust
    ):
        # ``ivregress_estat.ado:345-357`` (``OverIDliml``):
        #     if "`e(vcetype)'" != "" & "`forcenonrobust'" == "" {
        #         di as error "tests not available after LIML estimation with
        #                       robust VCE"
        #         di as error "use {cmd:forcenonrobust} to override"
        #
        # LIML has no robust/HAC overidentification test at all -- unlike 2SLS,
        # which switches to the Wooldridge score.  Reporting that score for LIML
        # would apply a 2SLS bread (``Xhat'Xhat``) to a k-class fit whose bread is
        # ``(1-kappa)X'X + kappa X'P_Z X``.
        raise ValueError(
            "estat overid: Stata does not report an overidentification test "
            f"after LIML estimation with a {cov_type} VCE "
            "(ivregress_estat.ado:354-357: 'tests not available after LIML "
            "estimation with robust VCE').  Refit with an unadjusted VCE for "
            "Sargan/Basmann, or use IV2SLS or IVGMM."
        )

    # ``ivregress_estat.ado:80-83``: "lags() only valid with models with HAC VCEs".
    if lags is not None and not is_hac:
        raise ValueError(
            "lags() only valid with models with HAC VCEs; this result used "
            f"{cov_type or 'the default nonrobust VCE'}"
        )
    if lags is not None and int(lags) < 0:
        raise ValueError("lags() must be nonnegative")

    if is_clustered:
        # ``ivregress_estat.ado:290-296`` refuses the robust test after
        # ``vce(cluster)``: "robust tests of overidentifying restrictions after
        # 2SLS are not available with clustered errors".
        raise ValueError(
            "estat overid: Stata does not report an overidentification test "
            f"after a clustered VCE (this result used {cov_type})"
        )

    if cov_type not in ("nonrobust", "ols", "") and not forcenonrobust:
        # Robust or HAC: Sargan and Basmann are left missing and the Wooldridge
        # score test is reported instead (``ivregress_estat.ado:175-261``).
        # ``ivregress_estat.ado:87-95``: a HAC VCE defaults lags to 1, while a
        # plain robust VCE never prewhitens (the ado's condition is
        # ``vcetype == "Robust"`` OR ``HAC & lags == 0``).
        #
        # ``forcenonrobust`` (``ivregress_postestimation.sthlp:443-451``) skips
        # this branch: the user has asked for Sargan/Basmann anyway, accepting
        # that their critical values assume i.i.d. normal errors.
        if lags is None:
            effective_lags = 1 if is_hac else 0
        else:
            effective_lags = int(lags)
        score = _wooldridge_score(structure, resid, lags=effective_lags)
        return OverIdResults(
            statistic=score,
            df=float(restrictions),
            pvalue=float(stats.chi2.sf(score, restrictions)),
            test="Wooldridge score",
        )
    n = resid.size
    rss_main = float(resid @ resid)
    if rss_main <= 0.0:
        raise ValueError(
            "estat overid: the main equation fits exactly, so the Sargan "
            "statistic is undefined"
        )

    # Auxiliary regression: the IV residuals on **all** instruments, which is
    # ``e(insts)`` in the ado -- included exogenous regressors *plus* excluded
    # instruments, with the constant supplied by ``_regress`` itself (so it is
    # not duplicated when ``exog`` already carries one).
    #
    # This detail is decisive: regressing on the excluded instruments alone
    # gives a different residual sum of squares and therefore a different
    # statistic (0.178 vs 0.435 on the auto data).  Note also why the ado's
    # ``N*(1 - rss_aux/rss_main)`` is legitimate -- ``rss_main`` here *is* the
    # centred total sum of squares of the residual series, so the expression is
    # exactly ``N * R2`` of the auxiliary regression.
    has_constant = any(_is_constant(name) for name in exog_names)
    included = [
        j for j, name in enumerate(exog_names) if not _is_constant(name)
    ]
    design_parts = []
    if has_constant:
        design_parts.append(np.ones(n))
    if included:
        design_parts.append(exog[:, included])
    design_parts.append(instruments)
    design = np.column_stack(design_parts)
    coefficients, *_ = np.linalg.lstsq(design, resid, rcond=None)
    aux_resid = resid - design @ coefficients
    rss_aux = float(aux_resid @ aux_resid)

    sargan = n * (1.0 - rss_aux / rss_main)
    sargan = max(sargan, 0.0)

    # --- Basmann finite-sample variant ----------------------------------
    # k is the number of coefficients in the AUXILIARY regression, not in the structural
    # equation. ``ivregress_estat.ado:169-174``:
    #
    #     qui _regress `resids' `allinst' if `touse' `wt', `constant'
    #     ...
    #     mat `basmann' = e(b)
    #     _ms_omit_info `basmann'
    #     local k = colsof(`basmann') - `r(k_omit)'
    #     scalar `basmann' = `sargan'*(e(N)-`k')/(e(N) - `sargan')
    #
    # ``allinst`` is the constant plus every instrument, so k = design.shape[1]. Counting
    # the structural equation's parameters instead (constant + exogenous + endogenous = 3
    # here) gave 1.1953 against Stata's 1.1923; the auxiliary regression has four columns
    # and reproduces 1.1923 exactly.
    k = int(design.shape[1])
    denominator = n - sargan
    if denominator > 0.0 and n > k:
        basmann = sargan * (n - k) / denominator
        basmann_p = float(stats.chi2.sf(basmann, restrictions))
    else:
        basmann = None
        basmann_p = None

    return OverIdResults(
        statistic=sargan,
        df=float(restrictions),
        pvalue=float(stats.chi2.sf(sargan, restrictions)),
        test="Sargan",
        basmann=basmann,
        basmann_pvalue=basmann_p,
    )
