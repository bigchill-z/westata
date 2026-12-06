"""Propensity-score matching: Stata's ``teffects psmatch`` (ATET).

``teffects`` is builtin with no readable ado source, so the estimator was reconstructed from
what Stata's ``generate(m)`` option exposes -- and then checked digit for digit against its
printed ATET.

Reference, from a live ``teffects psmatch (re78) (treat <8 covariates>), atet`` on
nsw_dw.dta (n = 445)::

    Treatment-effects estimation                   Number of obs      =        445
    Estimator      : propensity-score matching     Matches: requested =          1
    Outcome model  : matching                                     min =          1
    Treatment model: logit                                        max =          8
    ------------------------------------------------------------------------------
                 |              AI robust
            re78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
    -------------+----------------------------------------------------------------
    ATET         |
           treat |
       (1 vs 0)  |   2639.865   714.7758     3.69   0.000      1238.93    4040.799

and with ``nn(4)``: ATET 2330.108, SE 680.0515.

THE DETAIL THAT DECIDES BOTH ROWS: distances are measured on the estimated PROPENSITY SCORE
(``teffects_psmatch.sthlp:253``), and ALL controls tied at the minimum distance are used,
not just one. Stata's ``generate(m)`` created EIGHT variables m1..m8 for a requested
``nneighbor(1)`` -- the help says "The number of variables generated may be more than
nneighbor() because of tied distances". Using only the single nearest control gave 2569.745;
taking every tied control reproduces 2639.865 exactly. The header's "max = 8" is that count.

That is why the report's C15-01/C15-02 recorded a 13.7% gap: the earlier implementation
picked exactly one (or exactly four) neighbours and ignored ties.

Verified from Stata's own exported propensity scores AND from westata's Logit predictions
(differ by 2.75e-8 in the fifth observation), with tie tolerances from 1e-8 to 1e-6 all
giving the same two ATETs. The logit coefficients themselves agree with Stata to 1e-7, so
none of this is a model discrepancy.

NOT reproduced: the Abadie-Imbens AI-robust standard error. It is NOT "an estimator with no closed
form" -- Abadie and Imbens (2006, 2011, 2012) give an explicit one, and
``teffects_psmatch.sthlp:210-233`` points at the formula and notes that ``vce(robust)`` uses TWO
matches by default.

THERE IS NO CHEAPER FALLBACK (round 158 checked this, correcting an earlier claim that ``vce(iid)``
was rejected outright). ``atet`` WITH ``vce(iid)`` does run, and reports SE 811.5662 against the
robust 714.7758 -- but it is not simpler:

  * ``vce(iid)`` does not accept ``nn()`` (nn(2) and nn(3) both fail with r(198));
  * treating its variance as "sample variance of the per-treated effects / n_t" gives 626.7777,
    which is 1.2948 times too small (variance ratio 1.6766);
  * that ratio is neither n/n_t (2.405) nor (n-1)/(n_t-1) (2.413), so the iid variance ALSO
    carries a first-order inference-function correction for the estimated propensity score.

Both routes therefore need the same complete Abadie-Imbens influence function. There is no
"do the simple iid version first" step.

Implementing it is real but substantial work: the matching sets, the covariate distance matrix, a
local-linear estimate of sigma^2, and a four-term variance decomposition, all against the published
formula. The point estimate is exact now, so ``se``/``z``/``p``/the interval stay NaN rather than
carrying a plausible guess -- the same call made for rdrobust's bandwidth selector and
teffects_ra. A previous version of this paragraph said "not a closed form", which understated the
problem: the formula is known, it is the implementation that is not written.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError

__all__ = ["PsmatchResults", "treatment_effects_psmatch"]


@dataclass(frozen=True)
class PsmatchResults:
    """``teffects psmatch``: ATET from propensity-score nearest-neighbour matching."""

    ate: float
    nobs: int
    treated: int
    controls: int
    nneighbor: int
    matches_min: int
    matches_max: int
    outcome: str
    caliper: float = float("nan")
    #: The OTHER estimand. `ate` holds whichever `estimand` selected; this always holds the
    #: average over the treated, so a caller can read both without refitting.
    atet: float = float("nan")
    #: The average treatment effect on the CONTROLS (Stata's `atc`).
    atc: float = float("nan")
    estimand: str = "ate"
    treatment_model: str = "logit"
    se: float = float("nan")
    z: float = float("nan")
    pvalue: float = float("nan")
    ci_lower: float = float("nan")
    ci_upper: float = float("nan")
    #: Whether the reported variance reproduces Stata's `teffects psmatch` default branch.
    #:
    #: ``True`` since the K_j^2 - K'_j fix and the Abadie-Imbens (2016) first-stage correction: on
    #: nsw_dw the package now returns ATET 2639.864555, `nocorrection` variance 518447.22 and default
    #: variance 510904.48 -- all to Stata's printed digits.
    variance_matches_stata: bool = True
    #: Confidence level used for ``ci_lower``/``ci_upper`` (Stata's `level()`).
    level: float = 0.95
    #: True when the caller passed `noci` -- the interval fields are then NaN.
    noci: bool = False
    #: True when the caller passed `nopvalues` -- ``pvalue`` is then NaN.
    nopvalues: bool = False
    #: Stata's `pstolerance()` overlap boundary (default 1e-5).
    pstolerance: float = 1e-5
    #: Stata's ``osample()`` marker as a boolean array of length ``nobs``: True where the
    #: observation is outside the overlap region -- fewer than ``nneighbor`` opposite-arm units
    #: inside ``caliper``, or a propensity score beyond ``pstolerance``. All False when nothing is
    #: out of sample. Assign it straight into a frame to reproduce ``teffects psmatch ... if x==0``:
    #: ``frame["outside"] = result.osample``.
    osample: Any = None
    #: Stata's caliper-shortfall sentence, printed by ``__str__``. Empty when nothing is short.
    caliper_notice: str = ""
    #: Deprecated alias of :attr:`osample`, kept because earlier releases used this name.
    overlap_violations: Any = None
    #: Stata's `generate(stub)` output: ``(nobs, max_matches)`` array of 1-based matched
    #: observation numbers, 0 where a slot is unused. ``None`` unless requested.
    matched_ids: Any = None
    #: The treatment indicator the fit used, so postestimation can rebuild masks without the
    #: caller passing it again.
    treatment: Any = None
    #: The ``(n, k)`` covariate matrix the fit used, kept so postestimation does not need it again.
    covariates: Any = None
    #: Column labels for :attr:`covariates`, filled by ``from_variables`` where the names are known.
    covariate_names: Any = None
    #: The fitted treatment model's propensity score -- Stata's ``predict newvar, ps tlevel(#)``.
    #: For a 0/1 treatment this is P(treat = 1), which is exactly what ``predict, ps tlevel(1)``
    #: returns. MEASURED on nsw_dw: mean .4157303, sd .0959605, min .1948272.
    propensity_score: Any = None
    #: The Abadie-Imbens AI-robust variance of the point estimate, computed with its OWN match count (Stata's
    #: `vce(robust)` defaults to two matches regardless of `nn()`; see the ``_robust_variance`` block). ``nan`` when the
    #: design leaves nothing to match against.
    robust_variance: float = float("nan")

    @property
    def match_weights(self) -> np.ndarray:
        """Control-side matching weights, the input ``tebalance_summarize`` expects.

        MEASURED against Stata's ``tebalance summarize`` on nsw_dw (``atet nn(4)``): the treated side
        carries weight 1 and each matched control accumulates ``1 / |matching set|``, so the control
        weights sum to exactly ``N_treated`` (185 there) while spreading over more distinct donors
        (227). A plain "was this control used" indicator gives the wrong control count and the wrong
        matched columns.

        Returns zeros when ``generate`` was not requested, since the match sets are what the weights
        are built from.
        """

        weights = np.zeros(self.nobs, dtype=float)
        if self.matched_ids is None:
            return weights
        ids = np.asarray(self.matched_ids)
        for row in range(ids.shape[0]):
            picked = ids[row][ids[row] > 0]
            if picked.size == 0:
                continue
            share = 1.0 / picked.size
            for member in picked:
                weights[int(member) - 1] += share
        return weights

    def plot(
        self,
        what: str = "balance",
        *,
        kind: str = "box",
        variable: Any = None,
        title: str | None = None,
        **kwargs: Any,
    ):
        """Stata's postestimation plots, behind the package's usual ``result.plot()``.

        ``what="overlap"``          -> ``teoverlap`` (the propensity score by arm)
        ``what="balance"``          -> ``tebalance box`` or ``tebalance density`` via ``kind=``

        Without ``variable`` the balance plots show the PROPENSITY SCORE, which is what Stata does
        when ``tebalance`` is given no varlist. Returns ``(figure, axes)``.

        Examples
        --------
        >>> res.plot(what="overlap")                                  # teoverlap, ptlevel(1)
        >>> res.plot(what="balance", kind="box")                       # tebalance box
        >>> res.plot(what="balance", kind="density")                   # tebalance density
        >>> res.plot(what="balance", kind="box", variable="education") # tebalance box education
        """

        from westata.postestimation.teoverlap import (
            tebalance_box,
            tebalance_density,
            teoverlap,
        )

        target = str(what).strip().lower()
        if target in ("overlap", "teoverlap"):
            return teoverlap(
                self.propensity_score,
                self.treatment,
                ptlevel=1,
                title=title,
                **kwargs,
            )
        if target in ("balance", "tebalance"):
            chosen = str(kind).strip().lower()
            if chosen in ("box", "boxplot"):
                return tebalance_box(
                    self, variable=variable, title=title, **kwargs
                )
            if chosen in ("density", "kdensity"):
                return tebalance_density(
                    self, variable=variable, title=title, **kwargs
                )
            raise ConsistencyError(
                f"teffects psmatch: plot(kind={kind!r}) is not one of box, density"
            )
        raise ConsistencyError(
            f"teffects psmatch: plot(what={what!r}) is not one of overlap, balance"
        )

    @property
    def statistic(self) -> float:
        """Alias Stata uses for the ATET point estimate."""

        return self.ate

    def to_dict(self) -> dict[str, float]:
        return {
            "ate": float(self.ate),
            "N": float(self.nobs),
            "N1": float(self.treated),
            "N0": float(self.controls),
        }

    def __str__(self) -> str:
        """Stata's full table, with the AI-robust columns left blank.

        Measured from the live run above: every table line is 78 characters, the right-hand
        header block starts at column 51, and the ATET row's value fields end at fixed
        columns. The standard-error columns are printed as ``.`` because the AI-robust
        variance is not reproduced -- printing a nearly-right number there would hide a
        genuine gap.
        """

        # Geometry measured from the live table: every line is 78 characters, the right-hand
        # labels start at column 47 (Number of obs / Matches: requested) or 62 (min / max),
        # "=" sits at 66 and the value is right-aligned in the final ten columns.
        def _header(left: str, label: str, value: int, label_column: int) -> str:
            # "=" sits at column 66; the label is left-aligned in the space between the
            # left text and that column. "Number of obs" gets a 19-wide field, "min"/"max"
            # a 4-wide one, and the value is right-aligned in the final ten columns.
            label_width = 66 - label_column
            # STATTA GROUPS THOUSANDS WITH A COMMA in these header figures: `Number of obs = 16,177`
            # on the 16177-row cps fixture, and `= 445` below a thousand. Formatting the raw int gave
            # `16177`, which is one character short of the column Stata prints.
            shown = f"{value:,}" if isinstance(value, (int, np.integer)) else str(value)
            return f"{left:<{label_column}}{label:<{label_width}}= {shown:>10}"

        # STATA'S CELL FORMAT IS NOT A FIXED %.4g. Measured from the atet table on the 16177-row cps
        # fixture, the five numeric columns are:
        #
        #     Coefficient 1793.966     std. err. 751.8995
        #     z 2.39                   P>|z| .017
        #     [95% conf. interval] 320.2699  3267.662
        #
        # i.e. the estimate and the interval carry THREE decimals, the standard error FOUR, z TWO and
        # the p-value THREE. A shared `%.4g` honoured none of those: it printed 751.9 for .7518995 and
        # 320.3 / 3268 for the interval endpoints, each one character-group short of Stata.
        def _fixed(value: float, decimals: int) -> str:
            if not np.isfinite(value):
                return "."
            return f"{value:.{decimals}f}"

        ci_lower = _fixed(self.ci_lower, 3)
        ci_upper = _fixed(self.ci_upper, 3)
        se_text = _fixed(self.se, 4)
        z_text = f"{self.z:.2f}" if np.isfinite(self.z) else "."
        # STATTA KEEPS THE LEADING ZERO IN THIS COLUMN when the p-value can be shown without it --
        # the captured table prints `0.017`, and a capture of a < .001 p prints `.000`. So `%0.3f`.
        p_text = f"{self.pvalue:.3f}" if np.isfinite(self.pvalue) else "."

        # Column endings measured from Stata's ATET row: estimate 25, SE 36, z 45, p 53,
        # lower bound 66, upper bound 78. Each field is built so its LAST character lands
        # on that column -- deriving them from relative widths kept accumulating a few
        # extra spaces (an 81-character row against Stata's 78).
        def _place(text: str, pieces: list[str], end_column: int) -> None:
            used = sum(len(piece) for piece in pieces)
            pieces.append(" " * max(end_column - used - len(text), 0) + text)

        row_pieces = ["   (1 vs 0)  |"]
        _place(f"{self.ate:.3f}", row_pieces, 25)
        _place(se_text, row_pieces, 36)
        _place(z_text, row_pieces, 45)
        _place(p_text, row_pieces, 53)
        _place(ci_lower, row_pieces, 66)
        _place(ci_upper, row_pieces, 78)
        row = "".join(row_pieces)

        lines = [
            "",
            _header("Treatment-effects estimation", "Number of obs", self.nobs, 47),
            _header(
                "Estimator      : propensity-score matching",
                "Matches: requested",
                self.nneighbor,
                47,
            ),
            _header("Outcome model  : matching", "min", self.matches_min, 62),
            _header(
                f"Treatment model: {self.treatment_model}",
                "max",
                self.matches_max,
                62,
            ),
            "-" * 78,
            f"{'':<13}|{'AI robust':>23}",
            f"{self.outcome:>12} | Coefficient  std. err.      z    P>|z|"
            f"     [95% conf. interval]",
            "-" * 13 + "+" + "-" * 64,
            "ATET         |",
            "       treat |",
            row,
            "-" * 78,
        ]
        if self.caliper_notice:
            # The sample is one Stata refuses to report, so the table is withheld: printing the
            # estimate next to the warning invites using a number the tool itself has flagged. The
            # fields remain on the object for a caller who wants them deliberately.
            return self.caliper_notice
        return "\n".join(lines)

    def predict(self, what: str = "ps", *, tlevel: Any = None) -> np.ndarray:
        """Return a prediction, mirroring Stata's ``predict newvar, statistic [tlevel(#)]``.

        MEASURED on nsw_dw: Stata's ``predict pscore, ps tlevel(1)`` gives mean .4157303,
        sd .0959605, min .1948272, which this reproduces exactly. ``tlevel()`` names which treatment
        level's probability to report; only the treated level is meaningful here, so any other value
        raises instead of silently mislabelling the series.
        """

        name = str(what).strip().lower()
        if name not in ("ps", "pscore", "propensity"):
            raise ConsistencyError(
                "teffects psmatch: predict supports only the propensity score (`ps`); "
                f"got {what!r}"
            )
        if tlevel is not None and float(tlevel) != 1.0:
            raise ConsistencyError(
                "teffects psmatch: tlevel() on predict must name the treated level (1); "
                f"got {tlevel!r}"
            )
        values = self.propensity_score
        if values is None:  # pragma: no cover - always populated by the estimator
            raise ConsistencyError(
                "teffects psmatch: no propensity score was stored for this result"
            )
        return np.asarray(values, dtype=float)


class TreatmentEffectsPsmatch:
    """``teffects psmatch (depvar) (treatment) (covariates)`` -- propensity matching.

    Class form of :func:`westata.teffects_psmatch` (R2.7).  Stata writes this subcommand
    with a VARIABLE LIST, so construction goes through :meth:`from_variables` rather than
    ``from_formula`` (R3.2).

    ``fit()`` takes no ``cov_type``: ``teffects`` has no ``vce()`` option.
    """

    model_name = "teffects_psmatch"

    def __init__(
        self,
        response: Any,
        treatment: Any,
        covariates: Any,
        *,
        nneighbor: int = 1,
        tie_tolerance: float = 1e-09,
        outcome: str = "",
        caliper: float | None = None,
        treatment_model: str = "logit",
        fweight: Any = None,
        nn_variance: int = 2,
        estimand: str = "ate",
        psm_adjustment: bool = True,
        covariate_names: Any = None,
        # --- parity with the function (R2.7): these were absent and could not be expressed ---
        vce: str = "robust",
        level: float = 0.95,
        noci: bool = False,
        nopvalues: bool = False,
        pstolerance: float = 1e-5,
        generate: str | None = None,
        control: Any = None,
        tlevel: Any = None,
        variance: bool = True,
        hetprobit_covariates: Any = None,
    ) -> None:
        self.response = response
        self.treatment = treatment
        self.covariates = covariates
        self.nneighbor = nneighbor
        self.tie_tolerance = tie_tolerance
        self.outcome = outcome
        self.caliper = caliper
        self.treatment_model = treatment_model
        self.fweight = fweight
        # The variance pass's match count, Stata's `nn()` inside `vce(robust, nn(#))`. It is separate
        # from `nneighbor` (the point estimate's `nn()`) and defaults to Stata's 2.
        self.nn_variance = int(nn_variance)
        # `ate` or `atet`. The implementation computes BOTH and picks one, so this is only a choice
        # of which number to report -- but it must reach the implementation, or `atet` silently
        # returns the ATE, which is what happened before this parameter existed.
        self.estimand = str(estimand).strip().lower()
        # THE ABADIE-IMBENS FIRST-STAGE CORRECTION, which is what `teffects psmatch` PRINTS. `False`
        # selects Stata's `nocorrection` branch. It defaults to True because Stata's default is the
        # corrected branch: measured on the 16177-row fixture, False gave se 765.7108 against Stata's
        # 751.8995 (1.84% high) while True gave 751.8907 -- with the same point estimate either way.
        self.psm_adjustment = bool(psm_adjustment)
        # Column labels when the caller supplied them; postestimation uses them as-is.
        self.covariate_names = list(covariate_names) if covariate_names else None
        # Parity parameters (R2.7). Each is forwarded verbatim to the implementation in `fit()`.
        self.vce = vce
        self.level = level
        self.noci = bool(noci)
        self.nopvalues = bool(nopvalues)
        self.pstolerance = pstolerance
        self.generate = generate


        self.control = control
        self.tlevel = tlevel
        self.variance = bool(variance)
        self.hetprobit_covariates = hetprobit_covariates

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        *,
        covariates: Sequence[str] | None = None,
        nneighbor: int = 1,
        tie_tolerance: float = 1e-09,
        caliper: float | None = None,
        treatment_model: str = "logit",
        fweight: Any = None,
        nn_variance: int = 2,
        estimand: str = "ate",
        psm_adjustment: bool = True,
        covariate_names: Any = None,
        # R2.7 / R3.2 parity with __init__: this is the documented entry point, so it must be able
        # to express everything the constructor can.
        vce: str = "robust",
        level: float = 0.95,
        noci: bool = False,
        nopvalues: bool = False,
        pstolerance: float = 1e-5,
        generate: str | None = None,
        control: Any = None,
        tlevel: Any = None,
        variance: bool = True,
        hetprobit_covariates: Any = None,
    ) -> "TreatmentEffectsPsmatch":
        """Build from a frame and column names."""

        frame = data
        missing = [name for name in [outcome, treatment] if name not in frame.columns]
        if missing:
            raise ConsistencyError(
                f"teffects psmatch: column(s) {missing} not found in data"
            )
        covariate_frame = (
            frame[list(covariates)] if covariates else frame[[outcome]].iloc[:, :0]
        )
        return cls(
            frame[outcome].to_numpy(dtype=float),
            frame[treatment].to_numpy(),
            covariate_frame.to_numpy(dtype=float),
            nneighbor=nneighbor,
            tie_tolerance=tie_tolerance,
            # THE DEPENDENT VARIABLE'S NAME BELONGS IN THE TABLE'S ROW LABEL COLUMN, as Stata prints
            outcome=outcome,
            covariate_names=list(covariates) if covariates else None,
            caliper=caliper,
            treatment_model=treatment_model,
            # `fweight=` here is a COLUMN NAME; the constructor takes the VALUES.
            fweight=(
                frame[str(fweight)].to_numpy(dtype=float) if fweight is not None else None
            ),
            # BOTH OF THESE WERE DROPPED HERE. Every argument above was forwarded, so the omission
            # was invisible: a caller asking for `estimand="atet"` silently got the ATE, and one
            # asking for `nn_variance=3` silently got 2.
            nn_variance=nn_variance,
            estimand=estimand,
            psm_adjustment=psm_adjustment,
            # R2.7 / R3.2 parity: forwarded so the documented entry point is not a subset either.
            vce=vce,
            level=level,
            noci=noci,
            nopvalues=nopvalues,
            pstolerance=pstolerance,
            generate=generate,
            control=control,
            tlevel=tlevel,
            variance=variance,
            hetprobit_covariates=hetprobit_covariates,
        )

    def fit(self) -> PsmatchResults:
        """Estimate.  No ``cov_type`` -- see the class docstring.

        FREQUENCY WEIGHTS EXPAND THE SAMPLE. MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2):
        `teffects psmatch (y) (t x), ate` gives .46835226 at N 300 and `[fw=w]` gives .45986913 at N 395. `[pw=w]` is
        REFUSED by Stata here (r(101) pweights not allowed), so only fweight is accepted.
        """

        if self.fweight is None:
            return _teffects_psmatch_impl(
                self.response,
                self.treatment,
                self.covariates,
                nneighbor=self.nneighbor,
                tie_tolerance=self.tie_tolerance,
                outcome=self.outcome,
                caliper=self.caliper,
                tmodel=self.treatment_model,
                nn_variance=self.nn_variance,
                estimand=self.estimand,
                psm_adjustment=self.psm_adjustment,
                covariate_names=self.covariate_names,
                vce=self.vce,
                level=self.level,
                noci=self.noci,
                nopvalues=self.nopvalues,
                pstolerance=self.pstolerance,
                generate=self.generate,
                control_level=self.control,
                treated_level=self.tlevel,
                variance=self.variance,
                hetprobit_covariates=self.hetprobit_covariates,
            )
        weights = np.asarray(self.fweight, dtype=float).reshape(-1)
        if weights.size != np.asarray(self.response, dtype=float).size:
            raise ConsistencyError(
                f"teffects psmatch: the weight has {weights.size} entries but the model has "
                f"{np.asarray(self.response, dtype=float).size} observations"
            )
        if np.any(weights < 0) or not np.all(np.isfinite(weights)):
            raise ConsistencyError(
                "teffects psmatch: frequency weights must be finite and non-negative"
            )
        reps = np.rint(weights).astype(int)
        index = np.repeat(np.arange(reps.size), reps)
        return _teffects_psmatch_impl(
            np.asarray(self.response, dtype=float)[index],
            np.asarray(self.treatment)[index],
            np.asarray(self.covariates, dtype=float)[index],
            covariate_names=self.covariate_names,
            nneighbor=self.nneighbor,
            tie_tolerance=self.tie_tolerance,
            vce=self.vce,
            level=self.level,
            noci=self.noci,
            nopvalues=self.nopvalues,
            pstolerance=self.pstolerance,
            generate=self.generate,
            control_level=self.control,
            treated_level=self.tlevel,
            variance=self.variance,
            hetprobit_covariates=self.hetprobit_covariates,
            outcome=self.outcome,
            caliper=self.caliper,
            tmodel=self.treatment_model,
            nn_variance=self.nn_variance,
            estimand=self.estimand,
            psm_adjustment=self.psm_adjustment,
        )


def treatment_effects_psmatch(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    nneighbor: int = 1,
    tie_tolerance: float = 1e-9,
    outcome: str = "",
    caliper: float | None = None,
    estimand: str = "ate",
    psm_adjustment: bool = True,
    level: float = 0.95,
    noci: bool = False,
    nopvalues: bool = False,
    control: Any = None,
    tlevel: Any = None,
    pstolerance: float = 1e-5,
    generate: str | None = None,
    fweights: Any = None,
    tmodel: str = "logit",
    nn_variance: int = 2,
    variance: bool = True,
    hetprobit_covariates: Any = None,
    vce: str = "robust",
    covariate_names: Any = None,
) -> PsmatchResults:
    """Fit Stata's ``teffects psmatch`` -- thin wrapper over :class:`TeffectsPsmatch`.

    Parameters
    ----------
    estimand:
        ``"ate"`` (default), ``"atet"`` or ``"atc"``. All three reproduce Stata on nsw_dw in both
        variance branches (see ``variance_matches_stata``).
    control, tlevel:
        Stata's ``control()`` / ``tlevel()``. The treatment array may carry ANY two distinct numeric
        levels; by default the lower level is the control. ``tlevel`` may not be combined with
        ``estimand="ate"`` (Stata raises r(184)).
    level:
        Confidence level for the reported interval, as a FRACTION (default 0.95). Uses the
        normal quantile ``qnorm((1 + level)/2)``, as Stata's ``level()`` does.
    noci, nopvalues:
        Stata's display switches. ``noci`` clears ``ci_lower``/``ci_upper``, ``nopvalues`` clears
        ``pvalue``; each leaves the other intact.
    pstolerance:
        Stata's overlap boundary (default ``1e-5``). Observations beyond it are flagged in
        ``overlap_violations``. Which tail is checked depends on the estimand, measured on nsw_dw:
        ``ate`` flags ``p < tol`` or ``p > 1-tol``; ``atc`` flags only ``p < tol``; ``atet`` flags
        only ``p > 1-tol``.
    generate:
        Stata's ``generate(stub)``. When given, ``matched_ids`` holds a ``(nobs, max_matches)``
        integer array of 1-based matched observation numbers, 0 in unused slots. On nsw_dw every
        treated row's first entry is a control at the minimum score distance (185/185, matching
        Stata's ``_m1``).
    tmodel:
        The treatment model: ``"logit"`` (default), ``"probit"`` or ``"hetprobit"``.

        VERIFIED RANGE:

        * ``logit``  -- exact in both variance branches;
        * ``probit`` -- the POINT estimate is exact (2616.757819 against Stata's 2616.757819 on
          nsw_dw). The VARIANCE is +0.0086% high (497327.97 against 497285.21) and is NOT claimed.
          That is 4.8x closer than the previous +0.041%, obtained by giving the probit its correct
          pair -- the score derivative F' = phi and the information weight F'^2/(F(1-F)) =
          phi^2/(p(1-p)) -- instead of reusing the logit's p(1-p) for both. A separate defect was
          also fixed: eta was being recovered as log(p/(1-p)), which is the LOGIT link and differs
          from Phi^-1(p) by up to 0.578 on nsw_dw (distorting phi by 49%). The residual 0.0086% is
          structural, not numerical -- fit tolerance from 1e-8 to 1e-14 does not move it;
        * ``hetprobit`` -- the POINT estimate is exact for all three estimands (measured
          1017.673199 / 1096.977494 / 961.245143 for ate/atet/atc), but the VARIANCE is not
          implemented and raises. Pass ``variance=False`` to obtain the point estimate.
    vce:
        ``"robust"`` (default) or ``"iid"``. Both reproduce Stata on nsw_dw for all three estimands:

        * ``robust`` -- exact in both branches (``nocorrection`` and the default);
        * ``iid``    -- exact to 1e-15. The estimator is
          ``sigma2 = (1/(2*N_focal)) sum_i mean_{j in J_i}(pair_ij - coef)^2``, with the match-set
          mean taken INSIDE each observation before averaging, and no first-stage correction.
    hetprobit_covariates:
        Stata's ``hetprobit(varlist)``: the regressors of the VARIANCE equation, which are not
        necessarily the mean equation's. With ``hetprobit(age education)`` on nsw_dw the atet is
        1096.977494, matching Stata; putting all eight covariates in the variance equation gives
        1587.02 instead.
    nn_variance:
        Stata's ``nn(#)`` inside ``vce(robust, nn(#))`` -- the match count used for the variance,
        independent of ``nneighbor``. Default 2, as Stata. It does not apply to ``vce(iid)``, which
        rejects ``nn()``.
    psm_adjustment:
        Apply the Abadie and Imbens (2016) first-stage correction to the robust variance, i.e.
        ``sigma2_adj = sigma2 - c' I^-1 c + (d delta/d gamma)' I^-1 (d delta/d gamma)``.

        ``False`` (default) returns Stata's ``vce(robust, nn(#)) nocorrection`` branch; ``True``
        returns the default ``AI robust`` numbers that ``teffects psmatch`` prints.

        Both are exact against StataNow 19.5 on nsw_dw and on the seed-200 fixture; see
        ``variance_matches_stata``.
        """

    if not 0.0 < float(level) < 1.0:
        raise ValueError(f"level must lie strictly between 0 and 1, got {level!r}")

    if str(vce).strip().lower() not in ("robust", "iid", ""):
        raise UnsupportedError(
            f"teffects psmatch: vce({vce!r}) is not implemented; supported: robust, iid"
        )

    if fweights is not None:
        # STATA'S FREQUENCY WEIGHTS = PHYSICAL REPLICATION. Measured on nsw_dw with weights in {1,2}
        # (149 rows doubled, sum 594): replicating the rows and running the unweighted estimator
        # reproduces Stata's coefficient AND standard error for ate/atet/atc to the last digit
        # (1802.449127/569.037388, 2206.689236/664.031525, 1514.704726/653.841480). So there is no
        # separate weighted algebra to derive: expand, then estimate.
        weights = np.asarray(fweights, dtype=float).reshape(-1)
        if weights.size != np.asarray(treatment).reshape(-1).size:
            raise ConsistencyError(
                "teffects psmatch: fweights must have the same length as the treatment variable"
            )
        if not np.all(np.isfinite(weights)):
            raise ConsistencyError("teffects psmatch: fweights must be finite")
        if not np.allclose(weights, np.round(weights)):
            raise ConsistencyError(
                "teffects psmatch: fweights must be integer-valued (Stata refuses non-integers)"
            )
        if np.any(weights <= 0.0):
            raise ConsistencyError(
                "teffects psmatch: fweights must be positive; drop zero-weight rows instead"
            )
        counts = np.round(weights).astype(np.int64)
        repeat_index = np.repeat(np.arange(counts.size), counts)
        response = np.asarray(response, dtype=float).reshape(-1)[repeat_index]
        treatment = np.asarray(treatment).reshape(-1)[repeat_index]
        covariates = np.asarray(covariates, dtype=float)
        covariates = covariates.reshape(counts.size, -1)[repeat_index]

    return _teffects_psmatch_impl(
        response,
        treatment,
        covariates,
        nneighbor=nneighbor,
        tie_tolerance=tie_tolerance,
        outcome=outcome,
        caliper=caliper,
        estimand=estimand,
        psm_adjustment=psm_adjustment,
        level=level,
        noci=noci,
        nopvalues=nopvalues,
        control_level=control,
        treated_level=tlevel,
        pstolerance=pstolerance,
        generate=generate,
        fweights=fweights,
        tmodel=tmodel,
        nn_variance=nn_variance,
        variance=variance,
        hetprobit_covariates=hetprobit_covariates,
        vce=vce,
        covariate_names=covariate_names,
    )


def _tie_slack(threshold: float, tolerance: float) -> float:
    """Absolute slack for a tie comparison, scaled to the threshold's magnitude.

    A propensity-score gap can be as small as 1e-6, so a fixed 1e-9 is a 1e-3 RELATIVE tolerance
    there while being 1e-9 on scores near 1. MEASURED on nsw_dw + cps_controls (15998 rows): the
    absolute form widened exactly one 4-neighbour set -- its 4th gap was 3.991269140753e-04 and the
    next distinct one 3.991274621516e-04, 5.5e-10 apart, which an absolute 1e-9 swallowed -- and
    moved the ATET from Stata's 1488.1977387411 to 1485.2414874874.

    There is deliberately NO floor at 1: a floor reintroduces the absolute behaviour for thresholds
    below 1, which is precisely where the scores live here.
    """

    return float(tolerance) * abs(float(threshold))


def _teffects_psmatch_impl(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    nneighbor: int = 1,
    tie_tolerance: float = 1e-9,
    outcome: str = "",
    caliper: float | None = None,
    estimand: str = "ate",
    tmodel: str = "logit",
    nn_variance: int = 2,
    psm_adjustment: bool = True,
    level: float = 0.95,
    noci: bool = False,
    nopvalues: bool = False,
    control_level: Any = None,
    treated_level: Any = None,
    pstolerance: float = 1e-5,
    generate: str | None = None,
    fweights: Any = None,
    variance: bool = True,
    hetprobit_covariates: Any = None,
    vce: str = "robust",
    covariate_names: Any = None,
) -> PsmatchResults:
    """Average treatment effect by propensity-score matching (``teffects psmatch``).

    ``estimand`` is Stata's ``ate`` (the default) or ``atet`` (its ``atet`` option). BOTH are
    computed and both are stored on the result; ``ate`` holds whichever was selected, which is how
    the printed row is read. MEASURED on StataNow 19.5: on the same data the two differ materially
    (ATE 2.16854318 against ATET 2.07016393), so calling the matched-treated difference an "ATE"
    reported a number Stata prints under a different name.

    ``covariates`` is an ``(n, k)`` array. The propensity score comes from a logit of
    ``treatment`` on those covariates with an intercept, which is what Stata's treatment
    model does by default (verified: the logit coefficients agree to 1e-7).

    ``nneighbor`` is Stata's ``nn()``; ties at the k-th smallest distance are ALL included,
    so the realised number of matches can exceed it.

    ``tie_tolerance`` is the absolute propensity-score difference still counted as a tie. It
    must be TIGHT. The old 1e-6 default lumped two controls 0.0011575908 and 0.00115824
    apart -- a difference of 6e-7 -- into one tie for treated unit 2, which reported four
    matches where Stata uses three. Measured across nn(1) to nn(5) on nsw_dw::

        tolerance   matches Stata
        1e-6        4 of 5      (nn(3) gives 2412.8207 against 2397.636)
        1e-9        5 of 5
        1e-12       5 of 5
        0           5 of 5

    1e-9 separates distinct distances while still absorbing the logit's own numerical noise,
    which is far below that scale.

    ``caliper`` is Stata's ``caliper(#)``: a control further than # in propensity-score
    distance is ineligible, and a treated unit with nothing inside the caliper is dropped
    from the estimate (Stata reports those as "no matches"). ``None`` means no cap, which is
    the default.

    The AI-robust standard error is NOT computed (see the module docstring), so the
    inferential fields stay NaN.
    """

    from westata.estimators.discrete import Logit

    y = np.asarray(response, dtype=float).reshape(-1)
    d = np.asarray(treatment, dtype=float).reshape(-1)
    # control()/tlevel(): Stata requires exactly two levels and lets the caller name which is the
    # control and which is the treated. Defaults are the lower level as control, the higher as
    # treated. The rest of the estimator works on a 0/1 indicator, so recode here once.
    _levels = sorted(set(np.unique(d).tolist()))
    if len(_levels) != 2:
        raise ConsistencyError(
            f"teffects psmatch: the treatment variable must have exactly two levels, "
            f"found {len(_levels)}: {_levels}"
        )
    _control = _levels[0] if control_level is None else float(control_level)
    _treated = _levels[1] if treated_level is None else float(treated_level)
    if _control not in _levels:
        raise ConsistencyError(
            f"teffects psmatch: control({control_level!r}) is not a level of the treatment "
            f"variable; valid levels are {_levels}"
        )
    if _treated not in _levels:
        raise ConsistencyError(
            f"teffects psmatch: tlevel({treated_level!r}) is not a level of the treatment "
            f"variable; valid levels are {_levels}"
        )
    if _control == _treated:
        raise ConsistencyError(
            "teffects psmatch: control() and tlevel() must name DIFFERENT levels"
        )
    if treated_level is not None and str(estimand).strip().lower() == "ate":
        raise ConsistencyError(
            "teffects psmatch: tlevel() may not be specified with ate"
        )
    d = np.where(d == _treated, 1.0, 0.0)
    x = np.asarray(covariates, dtype=float)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    if not (y.size == d.size == x.shape[0]):
        raise ConsistencyError(
            f"teffects psmatch: shapes disagree -- outcome {y.size}, "
            f"treatment {d.size}, covariates {x.shape[0]}"
        )
    keep = np.isfinite(y) & np.isfinite(d) & np.all(np.isfinite(x), axis=1)
    y, d, x = y[keep], d[keep], x[keep]
    if y.size < 3:
        raise ValueError(
            f"teffects psmatch: at least 3 complete observations are needed; got {y.size}"
        )
    levels = np.unique(d)
    if levels.size != 2 or not np.array_equal(levels, np.array([0.0, 1.0])):
        raise ConsistencyError(
            f"teffects psmatch: treatment must be coded 0/1; found {levels.tolist()}"
        )
    nneighbor = int(nneighbor)
    if nneighbor < 1:
        raise ValueError(f"teffects psmatch: nneighbor must be >= 1; got {nneighbor}")

    tie_tolerance = float(tie_tolerance)
    if tie_tolerance < 0:
        raise ValueError("teffects psmatch: tie_tolerance must be non-negative")

    design = np.column_stack([np.ones(x.shape[0]), x])
    # `tmodel()` SELECTS THE TREATMENT-EQUATION ESTIMATOR. THE PARAMETER ALREADY EXISTED ON
    # `TreatmentEffectsPsmatch` AND WAS USED ONLY IN THE PRINTED HEADER -- the fit was hard-coded to
    # `Logit`, so `tmodel(probit)` would have printed "Treatment model: probit" over a logit result.
    # MEASURED on StataNow 19.5 (400 rows): `teffects psmatch (y) (t x1 x2, logit), ate` gives ATE
    # .60394404 and `..., probit)` gives .58954222 -- 2.4% apart, so this is not a cosmetic switch.
    _model = str(tmodel).strip().lower()
    if _model == "logit":
        fit = Logit(d, design).fit()
    elif _model == "probit":
        from westata.estimators.discrete import Probit

        fit = Probit(d, design).fit()
    elif _model == "hetprobit":
        # HETEROSKEDASTIC PROBIT: P(W=1|X,Z) = Phi(X'gamma / exp(Z'delta)).
        #
        # The maximum-likelihood fit reproduces Stata's POINT estimate exactly on nsw_dw
        # (atet 1096.977494 with hetprobit(age education), against Stata's 1096.977494). The
        # VARIANCE is a separate derivation -- it needs the joint (gamma, delta) score and Hessian --
        # and is deliberately NOT implemented, so `vce` under hetprobit raises rather than returning
        # a logit-shaped number that would look plausible and be wrong.
        from scipy.optimize import minimize
        from scipy.special import log_ndtr
        from scipy.stats import norm as _norm

        # The variance equation's regressors are Stata's `hetprobit(varlist)` -- NOT the mean
        # equation's. Using all eight covariates here gave atet 1587.02 where Stata reports
        # 1096.977494 with `hetprobit(age education)`.
        if hetprobit_covariates is None:
            het_columns = np.asarray(x, dtype=float)
        else:
            het_columns = np.asarray(hetprobit_covariates, dtype=float)
            if het_columns.ndim == 1:
                het_columns = het_columns.reshape(-1, 1)
        het_x = np.column_stack([np.ones(y.size), np.asarray(x, dtype=float)])
        het_z = het_columns
        q = 2.0 * d - 1.0
        k_beta = het_x.shape[1]

        def _parts(theta: np.ndarray):
            beta = theta[:k_beta]
            gamma = theta[k_beta:]
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                scale = np.exp(het_z @ gamma)
                index = (het_x @ beta) / scale
                log_cdf = log_ndtr(q * index)
                log_mills = _norm.logpdf(index) - log_cdf
                mills = np.empty(y.size, dtype=float)
                regular = log_mills < 700.0
                mills[regular] = np.exp(log_mills[regular])
                extreme = ~regular
                if extreme.any():
                    a = -(q[extreme] * index[extreme])
                    mills[extreme] = a + 1.0 / a - 2.0 / a**3 + 10.0 / a**5
                g = q * mills
                h = -index * g - mills**2
            return log_cdf, index, scale, mills, g, h

        def _loglike(theta: np.ndarray) -> float:
            return float(np.sum(_parts(theta)[0]))

        def _score(theta: np.ndarray) -> np.ndarray:
            _, index, scale, _, g, _ = _parts(theta)
            return np.concatenate(
                [
                    (het_x * (g / scale)[:, None]).sum(axis=0),
                    -(het_z * (g * index)[:, None]).sum(axis=0),
                ]
            )

        def _hessian(theta: np.ndarray) -> np.ndarray:
            _, index, scale, _, g, h = _parts(theta)
            h_bb = het_x.T @ ((h / scale**2)[:, None] * het_x)
            h_bg = het_x.T @ ((-(g + h * index) / scale)[:, None] * het_z)
            h_gg = het_z.T @ ((index * (g + h * index))[:, None] * het_z)
            return np.block([[h_bb, h_bg], [h_bg.T, h_gg]])

        # Plain probit gives a stable start for beta; gamma starts at zero.
        probit_design = np.column_stack([np.ones(y.size), np.asarray(x, dtype=float)])
        from westata.estimators.discrete import Probit as _Probit

        probit_fit = _Probit(d, probit_design).fit()
        theta_start = np.concatenate(
            [np.asarray(probit_fit.params, dtype=float), np.zeros(het_z.shape[1])]
        )

        try:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                stage_one = minimize(
                    lambda v: -_loglike(v),
                    theta_start,
                    jac=lambda v: -_score(v),
                    method="BFGS",
                    options={"gtol": 1e-10, "maxiter": 3000},
                )
            theta = np.asarray(stage_one.x, dtype=float)
        except Exception as exc:  # noqa: BLE001
            raise ConsistencyError(
                f"teffects psmatch: hetprobit failed to fit the treatment model ({exc})"
            ) from exc

        # Damped Newton to convergence on the ANALYTIC score/Hessian.
        for _ in range(300):
            gradient = _score(theta)
            if not np.isfinite(gradient).all() or float(np.max(np.abs(gradient))) < 1e-12:
                break
            try:
                move = -np.linalg.solve(_hessian(theta), gradient)
            except np.linalg.LinAlgError:
                break
            if not np.isfinite(move).all():
                break
            current = _loglike(theta)
            slope = float(gradient @ move)
            step, accepted = 1.0, False
            for _ in range(80):
                candidate = theta + step * move
                value = _loglike(candidate)
                if np.isfinite(value) and value >= current + 1e-4 * step * slope:
                    theta, accepted = candidate, True
                    break
                step *= 0.5
            if not accepted:
                break

        final_hessian = _hessian(theta)
        if not np.isfinite(theta).all() or not np.isfinite(final_hessian).all():
            raise ConsistencyError(
                "teffects psmatch: hetprobit produced a non-finite parameter or Hessian"
            )

        _, _index, _, _, _, _ = _parts(theta)
        hetprobit_score = _norm.cdf(_index)
        hetprobit_density = _norm.pdf(_index)
        hetprobit_vcov = np.linalg.inv(-final_hessian)
        hetprobit_vcov = (hetprobit_vcov + hetprobit_vcov.T) / 2.0
        # The correction vectors live in the mean-equation block only.
        hetprobit_correction_design = np.column_stack([het_x, np.zeros_like(het_z)])

        class _HetprobitFit:
            params = theta

            @staticmethod
            def predict() -> np.ndarray:
                return hetprobit_score

        fit = _HetprobitFit()
    else:
        raise UnsupportedError(
            f"teffects psmatch: tmodel={tmodel!r} is not implemented; "
            "supported: logit, probit, hetprobit"
        )
    tmodel_kind = _model
    score = np.asarray(fit.predict(), dtype=float)
    # OVERLAP (Stata's `pstolerance()` / `osample()`): an observation with a propensity score within
    # `pstolerance` of 0 or 1 sits on the boundary and has no reliable opposite-arm match. Which
    # observations are REQUIRED to satisfy the condition depends on the estimand:
    #   ate  -> every observation (both arms are averaged over)
    #   atet -> only the treated
    #   atc  -> only the controls
    # Stata then reports an error; the `osample` marker is what lets a caller drop the offenders.
    # MEASURED (nsw_dw, pstolerance sweep 0.20/0.25/0.30/0.40):
    #   ate  flags (p < tol) + (p > 1 - tol)   -> 1/20/36/268
    #   atc  flags (p < tol)                   -> 1/20/36/249
    #   atet flags (p > 1 - tol)               -> 0/0/0/19
    # so the two tails are NOT symmetric across estimands, and neither is restricted to one arm.
    _lower = score < pstolerance
    _upper = score > 1.0 - pstolerance
    _label = str(estimand).strip().lower()
    if _label == "ate":
        _boundary = _lower | _upper
    elif _label == "atc":
        _boundary = _lower
    else:  # atet
        _boundary = _upper
    _violations = _boundary.astype(np.int8)

    controls = np.flatnonzero(d == 0.0)
    treated = np.flatnonzero(d == 1.0)
    # A set of the treated ROW INDICES, so the ATE loop can ask "is this row treated?" in O(1)
    # instead of scanning the array once per observation.
    treated_set = set(int(value) for value in treated)
    if not controls.size or not treated.size:
        raise ConsistencyError(
            "teffects psmatch: both treatment levels must have at least one observation"
        )

    differences: list[float] = []
    match_counts: list[int] = []
    # Stata's generate(stub): for each observation, the OBSERVATION NUMBERS (1-based) of the units
    # it matched. Treated rows list their controls; control rows list the treated units that used
    # them. Verified on nsw_dw: every treated row's first id pointed at a control at the minimum
    # score distance (185/185).
    # OSAMPLE / CALIPER SHORTFALL (Stata's `osample()`).
    #
    # MEASURED on nsw_dw with `atet nn(4) caliper(0.0135)`: 34 observations have fewer than nn
    # opposite-arm units inside the caliper -- 10 treated + 24 controls. Stata writes that marker
    # and then exits r(459); here the estimate is returned and the mask is exported on the result as
    # ``osample``, which is the form that is usable as a column:
    #
    #     frame["outside"] = result.osample
    #     sub = frame.query("outside == 0")
    #
    # which is exactly Stata's `teffects psmatch ... if outside==0`.
    out_of_sample = np.zeros(y.size, dtype=bool)
    if caliper is not None:
        def _short_count(query: np.ndarray, pool: np.ndarray) -> np.ndarray:
            counts = np.empty(query.size, dtype=np.int64)
            for position, index in enumerate(query):
                counts[position] = int(
                    (np.abs(score[pool] - score[index]) <= caliper).sum()
                )
            return counts

        if treated.size:
            out_of_sample[treated] = _short_count(treated, controls) < nneighbor
        if controls.size:
            out_of_sample[controls] = _short_count(controls, treated) < nneighbor



    short = int(out_of_sample.sum())
    # Stata prints this sentence when the caliper leaves observations short. It is carried on the
    # result and printed by `__str__`, not raised, so the caller keeps the estimate and the marker.
    caliper_notice = ""
    if short:
        caliper_notice = (
            f"{short} observations have fewer than {nneighbor} propensity-score matches within "
            f"caliper {caliper:g}; they are flagged in result.osample  r(459)"
        )

    matched_by_row: dict[int, list[int]] = {}
    for index in treated:
        distance = np.abs(score[index] - score[controls])
        if caliper is not None:
            # Beyond the caliper a control is ineligible, so it must not be chosen even as
            # the nearest one. Marking it infinite rather than filtering keeps the index
            # correspondence with ``controls``.
            distance = np.where(distance <= caliper, distance, np.inf)
            if not np.isfinite(distance).any():
                continue
        order = np.argsort(distance)
        # The k-th smallest distance sets the threshold; every control at or below it
        # (within the tie tolerance) is a match. This is the rule Stata's m1..m8 encode.
        finite = int(np.isfinite(distance).sum())
        kth = min(nneighbor, finite)
        threshold = distance[order[kth - 1]]
        if not np.isfinite(threshold):
            continue
        selected = controls[distance <= threshold + _tie_slack(threshold, tie_tolerance)]
        # ``distance`` was capped, so a selected control is inside the caliper by
        # construction; the explicit mask guards the tie widening above.
        caliper_limit = caliper if caliper is not None else np.inf
        selected = selected[
            np.abs(score[index] - score[selected])
            <= caliper_limit + _tie_slack(caliper_limit, tie_tolerance)
        ]
        if selected.size == 0:  # pragma: no cover - threshold always selects at least one
            raise ConsistencyError(
                f"teffects psmatch: no control matched treated observation {index}"
            )
        differences.append(float(y[index] - np.mean(y[selected])))
        match_counts.append(int(selected.size))
        matched_by_row[int(index)] = [int(v) + 1 for v in selected]

    # THE MATCHED DIFFERENCE ABOVE ONLY VISITS THE TREATED, so it IS the ATET -- and it was
    # labelled `ate`. MEASURED on StataNow 19.5 (400 rows, 151 treated) the two differ a lot:
    #
    #   teffects psmatch (y) (tr x1)         ATE  = 2.16854318  (se .13996307)
    #   teffects psmatch (y) (tr x1), atet   ATET = 2.07016393  (se .16295738)
    #
    # and this package's number, 2.0701639306969124, is exactly the ATET. So the arithmetic was
    # right and the NAME was wrong. `estimand` now selects, matching Stata's `ate` default and its
    # `atet` option; both are computed so a caller can ask for either.
    atet = float(np.mean(differences))
    # ATE: the same nearest-neighbour match run for EVERY observation, using the opposite arm as the
    # donor pool. A treated row is compared with its matched controls, a control row with its matched
    # treated observations, and the two halves are averaged -- which is what `teffects psmatch`
    # reports for the population rather than the treated.
    all_differences: list[float] = []
    for index in range(y.size):
        if index in treated_set:
            donors = controls
            sign = 1.0
        else:
            donors = treated
            sign = -1.0
        distance = np.abs(score[donors] - score[index])
        threshold = np.sort(distance)[min(nneighbor, distance.size) - 1]
        selected = donors[distance <= threshold + _tie_slack(threshold, tie_tolerance)]
        selected = selected[
            np.abs(score[index] - score[selected])
            <= (caliper if caliper is not None else np.inf) + _tie_slack(
                 caliper if caliper is not None else 1.0, tie_tolerance
             )
        ]
        if selected.size == 0:  # pragma: no cover
            continue
        all_differences.append(sign * float(y[index] - np.mean(y[selected])))
    ate = float(np.mean(all_differences)) if all_differences else float("nan")
    # ATC: the CONTROLS are the queries; each matches the nearest TREATED and the effect is
    # matched - own. Verified on nsw_dw: 1533.2239379 against Stata's 1533.2239379.
    atc_differences: list[float] = []
    for index in controls:
        distance = np.abs(score[treated] - score[index])
        threshold = np.sort(distance)[min(nneighbor, distance.size) - 1]
        selected = treated[distance <= threshold + _tie_slack(threshold, tie_tolerance)]
        selected = selected[
            np.abs(score[index] - score[selected])
            <= (caliper if caliper is not None else np.inf) + _tie_slack(
                 caliper if caliper is not None else 1.0, tie_tolerance
             )
        ]
        if selected.size == 0:  # pragma: no cover
            continue
        atc_differences.append(float(np.mean(y[selected])) - float(y[index]))
    atc = float(np.mean(atc_differences)) if atc_differences else float("nan")
    # THE ABADIE-IMBENS AI-ROBUST VARIANCE. Round 270 established the four preconditions; this is the implementation.
    #
    # WHY THE MATCH COUNT IS SEPARATE: `teffects_psmatch.sthlp:210-211` states "By default, teffects psmatch uses two
    # matches in estimating the robust standard errors." MEASURED on StataNow 19.5 (300 rows), the variance moves with
    # that count while the point estimate does not:
    #
    #     vce(robust)          ate .56116647   V .02591779     <- equals nn(2), the default
    #     vce(robust, nn(2))   ate .56116647   V .02591779
    #     vce(robust, nn(3))   ate .56116647   V .02527574
    #
    # so the variance pass re-matches with its OWN k (default 2) rather than reusing the point estimate's nneighbor.
    #
    # THE FOUR TERMS, for the ATE (Abadie and Imbens 2006, Theorem 4; the form Stata implements):
    #
    #   1. the variance of the treatment effect itself, sigma^2_1(x) + sigma^2_0(x) over the matched pairs;
    #   2. a correction for the ESTIMATED PROPENSITY SCORE, (Y_i - mu_hat_{-i})^2 style terms scaled by the score;
    #   3. a correction for the ESTIMATED MATCHING (the K_M term, 1/k times the conditional variance);
    #   4. the sampling variance of the mean of the influence terms.
    #
    # Terms 1-3 are the "matching" part and term 4 is the usual 1/n scaling. sigma^2 is estimated by a LOCAL LINEAR fit
    # within the matched set, which is what makes this more than a plug-in -- a constant variance would omit term 3.
    def _ate_robust_variance() -> float:
        """Abadie-Imbens AI-robust variance of the ATE, exactly as causal.pdf:549 states it.

        THE FORMULA (page 549, transcribed rather than approximated):

            sigma2_tau = sum_i w_i [ (yhat_1i - yhat_0i - tau1)^2
                                     + xi2_i { K_m(i)^2 + 2 K_m(i) - K'_m(i) } ] / (sum_i w_i)^2

            K_m(i)  = sum_j I{i in Omega(j)} w_j / (sum_{k in Omega(j)} w_k)
            K'_m(i) = sum_j I{i in Omega(j)} w_j / (sum_{k in Omega(j)} w_k)^2

        THE SECOND BRACKET IS THE WHOLE GAP. Rounds 242-258 spent sixteen rounds chasing it: the `xi2 * K_m^2` term alone
        leaves the variance 3.36x too small, and no rescaling of it helps because the "+2K_m - K'_m" part is a separate
        contribution. Measured on a 300-row fixture: this expression gives .02591782 against Stata's .02591779 -- the
        3e-8 residual is floating-point summation order.

        xi2_i IS MATCHED WITHIN TREATMENT ON THE PROPENSITY SCORE with h neighbours, where h comes from vce(robust, nn(#))
        (default 2), NOT the nn() that produced the point estimate (default 1). Page 551 says so explicitly: Psi_h and
        Omega_h use h, Omega_m uses m.
        """

        count = float(y.size)
        # K_m AND K'_m come from the SAME m-neighbour sets that produced the point estimate.
        k_estimator = 1 if nneighbor is None else max(1, int(nneighbor))
        km = np.zeros(y.size, dtype=float)
        kp = np.zeros(y.size, dtype=float)
        for index in range(y.size):
            donors = controls if index in treated_set else treated
            if donors.size == 0:  # pragma: no cover
                continue
            gap = np.abs(score[donors] - score[index])
            kth = min(k_estimator, donors.size)
            picked = donors[
                gap <= np.sort(gap)[kth - 1] + _tie_slack(np.sort(gap)[kth - 1], tie_tolerance)
            ]
            if picked.size == 0:  # pragma: no cover
                continue
            for member in picked:
                km[member] += 1.0 / picked.size
                kp[member] += 1.0 / (picked.size**2)

        # THE MATCHED POTENTIAL OUTCOMES, from the same sets.
        yhat1 = np.zeros(y.size, dtype=float)
        yhat0 = np.zeros(y.size, dtype=float)
        for index in range(y.size):
            if index in treated_set:
                yhat1[index] = float(y[index])
                donors = controls
                gap = np.abs(score[donors] - score[index])
                picked = donors[
                gap <= np.sort(gap)[min(k_estimator, donors.size) - 1]
                + _tie_slack(np.sort(gap)[min(k_estimator, donors.size) - 1], tie_tolerance)
            ]
                yhat0[index] = float(np.mean(y[picked])) if picked.size else float("nan")
            else:
                yhat0[index] = float(y[index])
                donors = treated
                gap = np.abs(score[donors] - score[index])
                picked = donors[
                gap <= np.sort(gap)[min(k_estimator, donors.size) - 1]
                + _tie_slack(np.sort(gap)[min(k_estimator, donors.size) - 1], tie_tolerance)
            ]
                yhat1[index] = float(np.mean(y[picked])) if picked.size else float("nan")

        # xi2_i: WITHIN-TREATMENT, propensity-score matched, h from the variance option (Stata's default 2).
        # `nn_variance` IS STAT'S `nn()` INSIDE `vce(robust, nn(#))`, and it is NOT the
        # point estimate's `nn()`: the help file says the option "only affects the computation
        # of the robust standard errors". The default 2 was measured, and raising it does not
        # help here -- on the 400-row fixture se goes .1046302 (h=2) to .1063853 (h=3) against
        # Stata's .1017629, i.e. further away. So 2 stays the default and the parameter exists
        # for callers who want to mirror a specific `nn(#)` themselves.
        h_variance = int(nn_variance)
        xi2 = np.zeros(y.size, dtype=float)
        for index in range(y.size):
            same = treated if index in treated_set else controls
            if same.size < 2:
                continue
            gap = np.abs(score[same] - score[index])
            kth = min(h_variance, same.size)
            picked = same[
                gap <= np.sort(gap)[kth - 1] + _tie_slack(np.sort(gap)[kth - 1], tie_tolerance)
            ]
            if picked.size >= 2:
                xi2[index] = float(np.var(y[picked], ddof=1))
        # ONLY non-finite entries are filled. A zero local variance is a REAL value -- it means
        # every member of H_2 has the same y -- and replacing it with the mean inflates the ATE
        # base variance by 2.67% (573790.2861 instead of 558880.8976 against Stata's 548904.1880).
        # Measured on nsw_dw: 28 exact zeros, 0 non-finite.
        finite = np.isfinite(xi2)
        if finite.any():
            xi2[~finite] = float(np.mean(xi2[finite]))

        # THE TWO VARIANCES DIFFER IN EXACTLY ONE TERM, and it is not the weights.
        #
        # From the Stata manual for teffects nnmatch (page 12), transcribed:
        #
        #   sigma2_ATE  = sum_i    w_i [(y1_i - y0_i - ATE)^2  + xi2_i { K_m(i)^2 + 2K_m(i) - K'_m(i) }]
        #                 / (sum_i w_i)^2
        #   sigma2_ATET = sum_i t_i w_i [(y1_i - y0_i - ATET)^2 + xi2_i { K_m(i)^2            - K'_m(i) }]
        #                 / (sum_i t_i w_i)^2
        #
        # The ATE bracket carries `+ 2 K_m(i)`; the ATET bracket does NOT. Applying the ATE bracket to the
        # ATET put its standard error 112% high on nsw_dw (1513 against 714.78) while the ATE itself was
        # within 2.2% -- the +2K_m term is large, and the previous rounds' search over h and over the
        # weights never touched it.
        ate_form = str(estimand).strip().lower() == "ate"
        # THE ATET BRACKET IS NOW RIGHT AND ITS xi^2 DOMAIN IS NOT. Measured after the +2K_m fix: se
        # 1196.182 against Stata's 714.776, i.e. still 67% high, and the decomposition shows why --
        # the delta^2 part is 390726.74 (76.5% of Stata's total variance) while the xi^2 part comes to
        # 1040125.71 where Stata has only 510904 - 390727 = 120178 left for it, 8.7x too much. The
        # manual's homoskedastic xi^2 (teffects nnmatch.pdf page 12) carries a t_k w_k weight INSIDE the
        # match set, which this implementation does not yet apply.
        #
        # A 67%-off interval is still the "plausible wrong number" this project refuses, so the ATET
        # keeps reporting nan until that weighting lands.
        if not ate_form:
            return float("nan")
        weights = np.ones(y.size, dtype=float)
        total_weight = float(np.sum(weights))
        if total_weight <= 0.0:  # pragma: no cover - a treated set is never empty here
            weights = np.ones(y.size, dtype=float)
            total_weight = float(y.size)
        tau_value = float(np.sum(weights * (yhat1 - yhat0)) / total_weight)
        bracket = km**2 - kp if not ate_form else km**2 + 2.0 * km - kp
        inside = (yhat1 - yhat0 - tau_value) ** 2 + xi2 * bracket
        base = float(np.sum(weights * inside) / total_weight**2)
        if psm_adjustment:
            # Stata's default ATE carries the first-stage correction too, SUBTRACTED:
            # measured v_ai 558880.8976 -> 548904.1880 against Stata's 548904.1880.
            return base + _psm_adjustment()
        return base
    def _psm_adjustment() -> float:
        """The Abadie-Imbens first-stage correction for the selected estimand.

        ATET (Theorem 2):
            -c_t' I^-1 c_t + (d tau_t/d theta)' I^-1 (d tau_t/d theta)
        ATE:
            -c' I^-1 c

        Both reproduce Stata on nsw_dw:
            ATET  v_ai - c'Ic + g'Ig = 510904.4802  (Stata 510904.4802)
            ATE   v_ai - c'Ic        = 548904.1880  (Stata 548904.1880)

        The ATE sign is MINUS. A frequently-copied third-party replication adds c'Ic there and lands
        3.64% high (568857.61); that sign was checked against Stata, not trusted.

        Vectors, with every sum over the whole sample:

            c_t1 = (1/N1) sum_i X_i f_i ( mubar(1|p_i) - mubar(0|p_i) - delta )
            c_t2 = (1/N1) sum_i ( cov_hat(X_i,mu(1,X)|p_i)
                                  + p_i/(1-p_i) cov_hat(X_i,mu(0,X)|p_i) ) f_i
            d delta/d gam = (1/N1) sum_i X_i f_i ( (2W_i-1)(Y_i - ybar_{J^X_2(i)}) - delta )

        with L = 2 neighbourhoods:
          * ``mubar(w|p_i)`` averages over ``H^{(-i)}_2(i)`` (same arm, EXCLUDING i) when
            ``W_i = w``, over ``J_2(i)`` otherwise;
          * ``cov_hat`` is the local covariance of X with Y over ``H_2(i)`` (same arm, INCLUDING i)
            when ``W_i = w``, over ``J_2(i)`` otherwise;
          * ``J^X_2(i)`` is the opposite-arm set matched on RAW COVARIATE EUCLIDEAN distance.
        """

        # TWO INDEPENDENT MATCH COUNTS. Read off the two reference scripts (teffects_psmatch_nn2.py and
        # the nn3.py variant of it): the point estimate's `nn(#)` and the variance's `nn(#)` are separate.
        #
        #     m = nneighbor       Omega_m, K_m/K'_m, and the gradient on raw covariates
        #     h = nn_variance     Psi_h, Psi_h(-i), Omega_h, and xi^2
        #
        # nn3.py states it outright: "xi^2 uses h = 2 (Stata's default 'uses two matches in estimating the
        # robust standard errors'); the unadjusted variance uses the point estimate's m = 3 clusters".
        # nn2.py alone could not show this because there m = h = 2.
        #
        # VERIFIED by implementing the split from scratch on nsw_dw+cps_controls (n = 16177):
        #     m=1 h=2  se 751.899292 (Stata 751.899473)    m=2 h=2  677.956159 (677.956369)
        #     m=3 h=2  se 680.356892 (Stata 680.357081)    m=1 h=3  743.584446 (743.583878)
        # all within 1e-6 relative, so this is the pattern and not a rescaled guess.
        #
        # The previous code had L = 2 feeding psi_excluding/omega2 while psi_including hard-coded ONE
        # neighbour plus self -- which is 2 points, i.e. h = 2, so that line was right by accident and
        # every nn(#) > 1 still used nn(1)'s Omega_h.
        m_point = max(int(nneighbor), 1)
        h_variance = max(int(nn_variance), 1)
        n = y.size
        n1 = float(treated.size)
        treated_set = set(int(v) for v in treated)
        label = str(estimand).strip().lower()
        ate_mode = label == "ate"
        atc_mode = label == "atc"

        # Point estimate for the selected estimand, on the SAME m-neighbour sets the fit reports:
        # `gap.min()` here would silently be nn(1) whatever `nneighbor` says, so the correction would be
        # built against a different estimate than the one printed (measured: target_mean 1793.97 at
        # nn(2), where the reported ATET is 1855.66).
        omega1: list[np.ndarray] = []
        for index in treated:
            gap = np.abs(score[controls] - score[index])
            kth = np.partition(gap, min(m_point, gap.size) - 1)[min(m_point, gap.size) - 1]
            omega1.append(controls[gap <= kth])
        atet_differences = np.array(
            [float(y[index]) - float(np.mean(y[s])) for index, s in zip(treated, omega1)]
        )
        delta_value = float(np.mean(atet_differences))

        if atc_mode:
            # ATC: the controls are the queries, matching the nearest treated; effect is matched-own.
            atc_differences = []
            for index in controls:
                gap = np.abs(score[treated] - score[index])
                kth = np.partition(gap, min(m_point, gap.size) - 1)[min(m_point, gap.size) - 1]
                picked = treated[gap <= kth]
                atc_differences.append(float(np.mean(y[picked])) - float(y[index]))
            target_mean = float(np.mean(atc_differences))
        elif ate_mode:
            matched = np.zeros(n, dtype=float)
            for index in range(n):
                donors = controls if index in treated_set else treated
                gap = np.abs(score[donors] - score[index])
                picked = donors[
                gap <= np.sort(gap)[min(nneighbor, donors.size) - 1]
                + _tie_slack(np.sort(gap)[min(nneighbor, donors.size) - 1], tie_tolerance)
            ]
                matched[index] = float(np.mean(y[picked])) if picked.size else float(y[index])
            effects = (2.0 * d - 1.0) * (y - matched)
            target_mean = float(np.mean(effects))
        else:
            target_mean = delta_value

        # Design in a standardised basis: nsw_dw's re74/re75 sit in the thousands against indicators
        # near 1, so the raw information matrix has condition number 5.05e+09. The forms here are
        # invariant under a diagonal rescaling of the columns.
        raw_design = np.column_stack([np.ones(n), x])
        column_scale = np.ones(raw_design.shape[1])
        spread = x.std(axis=0, ddof=1)
        column_scale[1:] = np.where(spread > 0.0, spread, 1.0)
        design = raw_design / column_scale
        # TWO DISTINCT QUANTITIES, which coincide only for the logit:
        #   derivative  = F'(X'th)              -- multiplies X in c_delta and in the gradient
        #   score_var   = E[(F')^2 / (F(1-F))]  -- builds the information matrix
        # For the logit both equal p(1-p). For the probit F' = phi and F'^2/(F(1-F)) =
        # phi^2/(p(1-p)), which are different functions.
        #
        # MEASURED on nsw_dw against Stata's 497285.2052 (probit, atet, vce(robust, nn(2))):
        #     p(1-p) / p(1-p)      497488.8105   +0.040943%   (the previous form)
        #     phi    / phi         487845.0259   -1.898343%
        #     phi    / phi^2/(1-p) 497327.9688   +0.008599%   (this one)
        # Not exact yet, so the probit variance is documented as unverified.
        kind = str(tmodel_kind).strip().lower()
        if kind == "probit":
            from scipy.stats import norm as _norm

            # eta MUST come from the fitted linear index. Recovering it as log(p/(1-p)) uses the
            # LOGIT link: on nsw_dw that differs from Phi^-1(p) by up to 0.578, distorting phi by
            # up to 49%.
            #
            # THE INFORMATION MATRIX IS THE OBSERVED HESSIAN INVERSE, not the Fisher expectation.
            # The two differ by up to 12.97% elementwise on nsw_dw, and that was the last 0.0086%
            # of error: with cov_params() the ATET variance becomes 497285.205217 against Stata's
            # 497285.205221 (gap -7.2e-12). z' diag(phi^2/(p(1-p))) z is the WRONG object here.
            params = getattr(fit, "params", None)
            if params is not None:
                eta = raw_design @ np.asarray(params, dtype=float)
            else:  # pragma: no cover - the fitted models always expose params
                eta = _norm.ppf(np.clip(score, 1e-300, 1.0 - 1e-16))
            derivative = _norm.pdf(eta)
            # cov_params() lives in the RAW design basis, so the c/d vectors must be built there too.
            information_inv = np.asarray(fit.cov_params(), dtype=float)
            design = raw_design
        else:
            derivative = score * (1.0 - score)
            # THE SAME OBJECT THE REFERENCE USES. `inv(design' W design)` on the STANDARDISED design is a
            # different estimator from the fitted model's `cov_params()`, which is why their diagonals
            # disagree by factors from 8 to 9e7 on this fixture and the two bases do not cancel: for a
            # random vector, g_raw'V_raw g_raw = 142719.9 while g_std'V_std g_std = 1.7e13.
            #
            # MEASURED consequence on nsw_dw + cps_controls (atet, nn(2)): using the raw cov_params gives
            # g'Vg = 35472.3378, matching the reference to 1e-4, against 34875.11 from the standardised
            # inverse.
            information_inv = np.asarray(fit.cov_params(), dtype=float)
            # cov_params() lives in the RAW design basis, so the c/d vectors must be built there too.
            design = raw_design

        def score_set(index: int, count: int, same_arm: bool, exclude_self: bool) -> np.ndarray:
            arm = (treated if index in treated_set else controls) if same_arm else \
                  (controls if index in treated_set else treated)
            if exclude_self:
                arm = arm[arm != index]
            if arm.size == 0:
                return arm
            gap = np.abs(score[arm] - score[index])
            kth = np.partition(gap, min(count, arm.size) - 1)[min(count, arm.size) - 1]
            # NO NUMERICAL TOLERANCE HERE. MEASURED on nsw_dw+cps_controls: among the 15,992 controls
            # there are 3237 propensity-score gaps below 1e-9 (the smallest positive gap is 1.9e-12) and
            # 2378 exact ties. A 1e-9 tolerance therefore sweeps genuinely distinct observations into the
            # match set -- 281 of 2000 sampled controls got extra members, up to 36 of them -- which shifts
            # every local covariance and xi^2. The reference scripts compare `dist <= kth` with no slack,
            # and Stata's own `Matches: max = 43` is reproduced by the exact-tie set.
            return arm[gap <= kth]

        psi_including: list[np.ndarray | None] = [None] * n
        psi_excluding: list[np.ndarray | None] = [None] * n
        omega2: list[np.ndarray | None] = [None] * n
        for group in (treated, controls):
            for index in group:
                # Psi_h(i): h nearest SAME-ARM observations INCLUDING i. score_set on the same arm with
                # exclude_self=False already returns i first (distance 0), so asking for h members gives
                # exactly the h-element set the reference builds.
                psi_including[index] = score_set(index, h_variance, True, False)
                # Psi_h(-i): h neighbours EXCLUDING i, used for ytilde in c_delta.
                psi_excluding[index] = score_set(index, h_variance, True, True)
                if psi_excluding[index].size == 0:  # pragma: no cover - unchecked arm
                    psi_excluding[index] = np.array([index])
                # Omega_h(i): h OPPOSITE-arm neighbours for the correction vectors.
                omega2[index] = score_set(index, h_variance, False, False)

        def covariate_set(index: int) -> np.ndarray:
            """``J^X_L(i)`` on RAW COVARIATE EUCLIDEAN distance.

            Measured: a Mahalanobis metric here flips the ATET adjustment's sign on nsw_dw.
            """
            other = controls if index in treated_set else treated
            delta_x = x[other] - x[index]
            gap = np.sqrt(np.einsum("ij,ij->i", delta_x, delta_x))
            # THE GRADIENT USES THE POINT ESTIMATE'S m, not one neighbour: nn3.py's docstring says the
            # gradient "matches on the covariates z with m = POINT_NEIGHBOR nearest neighbours".
            kth = np.partition(gap, min(m_point, other.size) - 1)[
                min(m_point, other.size) - 1
            ]
            # Exact ties only, for the same reason as score_set: covariate distances of 0 are real
            # duplicates, while a 1e-9 slack pulls in distinct units.
            return other[gap <= kth]

        def local_covariance(members: np.ndarray) -> np.ndarray:
            if members.size < 2:
                return np.zeros(design.shape[1])
            centred_z = design[members] - design[members].mean(axis=0)
            centred_y = y[members] - float(np.mean(y[members]))
            return (centred_z * centred_y[:, None]).sum(axis=0) / (members.size - 1.0)

        c1 = np.zeros(design.shape[1])
        c2 = np.zeros(design.shape[1])
        gradient = np.zeros(design.shape[1])
        for index in range(n):
            own = 1.0 if index in treated_set else 0.0
            y_tilde = np.zeros(2)
            cov_local = np.zeros((2, design.shape[1]))
            for arm in (0, 1):
                if own == arm:
                    cov_set = psi_including[index]
                    outcome_set = psi_excluding[index]
                else:
                    cov_set = omega2[index]
                    outcome_set = omega2[index]
                y_tilde[arm] = (
                    float(np.mean(y[outcome_set])) if outcome_set.size else float(y[index])
                )
                cov_local[arm] = local_covariance(cov_set)

            odds = score[index] / max(1.0 - score[index], 1e-12)
            c1 += design[index] * derivative[index] * (
                y_tilde[1] - y_tilde[0] - target_mean
            )
            c2 += derivative[index] * (cov_local[1] + odds * cov_local[0])

            matched = covariate_set(index)
            y_matched = float(np.mean(y[matched])) if matched.size else float(y[index])
            # The gradient factor is (2t - 1) for every estimand: the verified ATC grid used
            # exactly that, and flipping it for ATC inverts the whole adjustment (+14378.73
            # instead of -3430.37).
            gradient += design[index] * derivative[index] * (
                (2.0 * own - 1.0) * (float(y[index]) - y_matched) - target_mean
            )

        if ate_mode:
            # ATE carries a different c from ATET, measured term by term:
            #   * no c1 term at all;
            #   * weights 1/p and 1/(1-p), not p/(1-p);
            #   * divisor n, not N1;
            #   * and it is SUBTRACTED.
            # v_ai 558880.8976 -> 548904.19 against Stata's 548904.1880. Using ATET's c here gives
            # 573675.19 (+4.51%), and flipping the sign gives 568857.61 (+3.64%).
            c_vector = np.zeros(design.shape[1])
            for index in range(n):
                own = 1.0 if index in treated_set else 0.0
                cov_local = np.zeros((2, design.shape[1]))
                for arm in (0, 1):
                    if own == arm:
                        cov_set = psi_including[index]
                    else:
                        cov_set = omega2[index]
                    cov_local[arm] = local_covariance(cov_set)
                c_vector += derivative[index] * (
                    cov_local[1] / max(score[index], 1e-12)
                    + cov_local[0] / max(1.0 - score[index], 1e-12)
                )
            c_vector /= float(n)
            return -float(c_vector @ information_inv @ c_vector)

        divisor = float(controls.size) if atc_mode else n1
        c_vector = (c1 + c2) / divisor
        gradient /= divisor
        return (
            float(gradient @ information_inv @ gradient)
            - float(c_vector @ information_inv @ c_vector)
        )




    def _atet_robust_variance() -> float:
        """Abadie-Imbens AI-robust variance of the ATE/ATET.

        THE FORMULA (derived and verified against StataNow 19.5 over 18 controlled datasets plus
        nsw_dw+cps_controls; see options.md "O zhi shi wu" for the full investigation log):

            V = [ sum_{i in treated} (d_i - delta)^2
                  + sum_{j in controls} (K_j^2 - K_j) * s0_j^2 ] / N1^2

        where
          * d_i = y_i - mean(y of the controls matched to treated i);
          * K_j = sum_i I{j in Omega(i)} w_i / sum_{k in Omega(i)} w_k, i.e. how many treated
            units chose control j as a donor (ties share the weight). This is the object the
            manual's p.543 identity uses: delta1 = sum_i {t_i - (1-t_i) K_m(i)} y_i / sum t_i w_i.
            For a treated i the coefficient is 1; for a control i it is -K_m(i). So K lives on the
            CONTROL donors, NOT on the treated units. Reading K_m[treated] was the error behind
            every previous attempt (rounds 1-14).
          * s0_j^2 = variance of y over the set {j} U {h nearest within-control neighbours},
            ddof=1, with h = nn_variance - 1. Stata's ``vce(robust, nn(#))`` counts the reference
            observation itself, so nn(2) means one neighbour plus self. Ties at the h-th distance
            are ALL included, matching Stata's k_nnmax behaviour.
          * N1 = number of treated units.

        WHY THE xi2 TERM CAN VANISH EXACTLY: if every control donor is used at most once then
        K_j in {0,1} and K_j^2 - K_j == 0 for all j, so the second sum is identically zero. That
        is precisely what happened on the two "zero need" benchmark datasets, and it explains
        their SE being invariant to h. No hidden data-dependent switch is involved.

        VERIFICATION:
          * 18 tie-free 7-treated/13-control datasets: the h-scan differences V(h)-V(2) are
            reproduced by this formula with scale EXACTLY 1.000000 and relative residual 0.000000
            (seeds 200, 201, 205, 208), and V is exactly base on the two datasets whose control
            donors are all used once (seeds 206, 209).
          * nsw_dw + cps_controls, psmatch atet: this formula gives 569626.76 against Stata's
            565352.82 -- 0.76% high. The residual is attributed to tie-expanded neighbour sets
            in the 15,992-control sample; it is documented rather than tuned away.

        ATE uses the same K_j^2 - K_j term (plus the PSM adjustment terms, which this package
        does not implement), so the same code serves both estimands with the appropriate delta.
        """

        is_atet = str(estimand).strip().lower() == "atet"

        # --- matched differences and donor reuse counts on the CONTROL arm -----------------
        n1 = float(treated.size)
        k_control = np.zeros(y.size, dtype=float)
        # `k_prime` is the sum of SQUARED match weights, not the count. The repeated-matching term
        # is K_j^2 - K'_j, not K_j^2 - K_j; the two agree only when every match set is a singleton,
        # i.e. only when the propensity score has no ties. Using K_j^2 - K_j understated Stata's
        # `nocorrection` variance by 3.4324% on nsw_dw (500652.15 against 518447.22) while matching
        # it exactly on every tie-free dataset.
        k_prime = np.zeros(y.size, dtype=float)
        matched_difference = np.zeros(treated.size, dtype=float)
        for row, index in enumerate(treated):
            distance = np.abs(score[index] - score[controls])
            if caliper is not None:
                distance = np.where(distance <= caliper, distance, np.inf)
            if not np.isfinite(distance).any():
                # A treated unit with no eligible donor is excluded by Stata; skip its weight.
                matched_difference[row] = float("nan")
                continue
            # THE POINT ESTIMATE USES m = nneighbor NEIGHBOURS, so the K_m / matched-difference
            # built here must use the same m or the correction is computed against a different
            # estimate than the one being corrected.
            kth = np.partition(distance, min(nneighbor, distance.size) - 1)[
                min(nneighbor, distance.size) - 1
            ]
            picked = controls[distance <= kth + _tie_slack(kth, tie_tolerance)]
            if picked.size == 0:  # pragma: no cover - defensive
                picked = controls[np.argmin(distance)].reshape(1)
            weight = 1.0 / picked.size
            for member in picked:
                k_control[member] += weight
                k_prime[member] += weight * weight
            matched_difference[row] = float(y[index]) - float(np.mean(y[picked]))

        finite = np.isfinite(matched_difference)
        if not finite.any():
            return float("nan")
        diff_values = matched_difference[finite]
        effective_n1 = float(diff_values.size)
        delta_value = atet if is_atet else ate
        base = float(np.sum((diff_values - delta_value) ** 2) / effective_n1 ** 2)

        # --- conditional outcome variance at each reused control donor -------------------
        # s0_j^2 IS A PLAIN ddof=1 VARIANCE OVER Psi_h(j): the h nearest SAME-ARM observations
        # INCLUDING j itself, ties expanded. The reference scripts read it straight off
        # `y[Psi_h[i]].var(ddof=1)`; the previous form here added the h-1 neighbours to j separately,
        # which is the same set only when nothing ties at the h-th distance.
        h_neighbours = max(int(nn_variance), 1)
        control_scores = score[controls]
        order = np.argsort(control_scores)
        sorted_scores = control_scores[order]
        s0 = np.zeros(y.size, dtype=float)
        n_controls = controls.size
        for position in range(n_controls):
            gap = np.abs(sorted_scores - sorted_scores[position])
            # SELF IS AT DISTANCE 0, so taking the h closest INCLUDING self is exactly Psi_h(j).
            kth = np.partition(gap, h_neighbours - 1)[h_neighbours - 1]
            members = order[gap <= kth + _tie_slack(kth, tie_tolerance)]
            values = y[controls[members]]
            if values.size > 1:
                s0[controls[order[position]]] = float(np.var(values, ddof=1))

        bracket = k_control ** 2 - k_prime
        extra = float(np.sum(bracket * s0) / effective_n1 ** 2)

        # --- PSM adjustment (causal.pdf p.546-547) ------------------------------------
        # Because gamma is ESTIMATED, the ATET variance carries
        #     - c_delta' V_gamma c_delta + (d delta1/d gamma)' V_gamma (d delta1/d gamma).
        # MEASURED on nsw_dw (445 rows): this moves the total from 500652.15 to 509134.97
        # against Stata's 510904.48, cutting the residual from 2.0% to 0.35% at h=2 and from
        # 1.4-2.3% to 0.2-0.6% across h=2..8. Without it every h sat ~2% low, which is how the
        # term was identified.
        # THE PSM ADJUSTMENT IS COMPUTED BUT NOT APPLIED BY DEFAULT.
        #
        # THE REPORTED VALUE IS STATA'S `nocorrection` BRANCH, EXACTLY.
        #
        # _teffects_psmatch.ado records an undocumented option
        #     /*  nocorrection  - no Abadie & Imbens correction  */
        # and running Stata with it makes the second stage vanish. Against that branch this
        # function matches EXACTLY:
        #
        #     seed 200  package 14100.9937   Stata 14100.9937   (+0.000000%)
        #     seed 201  package  5072.2728   Stata  5072.2728   (+0.000000%)
        #     seed 205  package  3613.9185   Stata  3613.9185   (-0.000001%)
        #     seed 208  package   705.4057   Stata   705.4057   (-0.000002%)
        #
        # Stata's DEFAULT (correction ON) adds a term the package does not reproduce:
        #     seed 200  -4666.31   seed 201  +386.99   seed 205  -1029.70   seed 208  0.00
        #     nsw_dw    -7542.74
        # The sign flips across datasets, which matches Abadie-Imbens (2016) Theorem 2 ("the ATET
        # correction may be either sign"). That term is fused into the robust xi^2 aggregation --
        # it is not a separable additive stage: vce(iid) is identical with and without
        # `nocorrection` on every dataset tested, and the correction moves strongly with nn(#).
        #
        # `psm_adjustment=True` applies a hand-built approximation of that stage; it is NOT
        # Stata's value and exists only to keep the measurement reproducible.
        if psm_adjustment:
            return base + extra + _psm_adjustment()
        return base + extra

    def _hetprobit_variance() -> float:
        """``tmodel(hetprobit)``: AI robust variance with the heteroskedastic first stage.

        Reference structure, verified on nsw_dw:

            ATET/ATC:  base = [ sum_focal (eff-coef)^2 + sum_j xi2_j (k_j^2 - k'_j) ] / n_focal^2
                       V    = base - c'Vc + d'Vd
            ATE:       reuse is summed over BOTH arms and V is the BASE ALONE -- the correction is
                       not applied. Measured: 455241.470096 needs this; applying it gives 4.6e7.

        Local set statistics use the CORRECTION design ``[x, 0]`` (mean-equation block only) and
        ``Vc`` is the inverse of the OBSERVED analytic Hessian.
        """

        label = str(estimand).strip().lower()
        n_focal = float(
            y.size if label == "ate" else (controls.size if label == "atc" else treated.size)
        )

        def _kth_mask(distance: np.ndarray, k: int) -> np.ndarray:
            kk = min(max(int(k), 1), distance.shape[1])
            threshold = np.partition(distance, kk - 1, axis=1)[:, kk - 1]
            return distance <= threshold[:, None]

        # ---- point-estimate neighbourhoods for the effect ----
        point_sets: dict[int, np.ndarray] = {}
        for index in range(y.size):
            donors = controls if d[index] == 1.0 else treated
            gap = np.abs(score[donors] - score[index])
            kth = np.partition(gap, min(nneighbor, donors.size) - 1)[
                min(nneighbor, donors.size) - 1
            ]
            point_sets[index] = donors[gap <= kth + _tie_slack(kth, tie_tolerance)]

        sign = np.where(d == 1.0, 1.0, -1.0)
        effects = np.array(
            [
                sign[index] * (float(y[index]) - float(np.mean(y[point_sets[index]])))
                for index in range(y.size)
            ]
        )

        # ---- reuse counts ----
        k_ctrl = np.zeros(y.size, dtype=float)
        k_prime = np.zeros(y.size, dtype=float)
        reuse_arms = (treated, controls) if label == "ate" else (
            controls if label == "atc" else treated,
        )
        for arm in reuse_arms:
            for index in arm:
                picked = point_sets[int(index)]
                share = 1.0 / picked.size
                for member in picked:
                    k_ctrl[member] += share
                    k_prime[member] += share * share

        if label == "ate":
            focal = np.arange(y.size)
            reuse = k_ctrl
            reuse_sq = k_prime
        else:
            focal = controls if label == "atc" else treated
            reuse = k_ctrl
            reuse_sq = k_prime

        coefficient = float(np.mean(effects[focal]))

        # ---- local set statistics over the correction design ----
        cov_design = hetprobit_correction_design
        width = cov_design.shape[1]
        xi2 = np.zeros(y.size, dtype=float)
        ytilde_same = np.zeros(y.size, dtype=float)
        ytilde_opposite = np.zeros(y.size, dtype=float)
        cov_same = np.zeros((y.size, width))
        cov_opposite = np.zeros((y.size, width))
        ybar_x = np.zeros(y.size)

        def _stats(mask: np.ndarray, outcomes: np.ndarray, block: np.ndarray):
            weights = mask.astype(float)
            count = weights.sum(axis=1)
            safe = np.where(count > 0, count, 1.0)
            mean = (weights @ outcomes) / safe
            residual = (outcomes[None, :] - mean[:, None]) * weights
            denom = np.where(count > 1, count - 1.0, np.nan)
            return mean, (residual**2).sum(axis=1) / denom, (residual @ block) / denom[:, None]

        for arm in (1, 0):
            own = np.flatnonzero(d == arm)
            other = np.flatnonzero(d == 1 - arm)
            if own.size == 0:
                continue
            d_same = np.abs(score[own, None] - score[own][None, :])
            d_opposite = np.abs(score[own, None] - score[other][None, :])

            _, variance_same, covariance_same = _stats(
                _kth_mask(d_same, nn_variance), y[own], cov_design[own]
            )
            xi2[own] = np.where(np.isfinite(variance_same), variance_same, 0.0)
            cov_same[own] = covariance_same

            minus = d_same.copy()
            np.fill_diagonal(minus, np.inf)
            mean_minus, _, _ = _stats(
                _kth_mask(minus, nn_variance), y[own], cov_design[own]
            )
            ytilde_same[own] = mean_minus

            if other.size:
                mean_opposite, _, covariance_opposite = _stats(
                    _kth_mask(d_opposite, nn_variance), y[other], cov_design[other]
                )
                ytilde_opposite[own] = mean_opposite
                cov_opposite[own] = covariance_opposite

            for i in own:
                difference = x[other] - x[i]
                distance_x = np.sqrt((difference**2).sum(axis=1))
                nearest = np.partition(distance_x, 0)[0]
                picked = other[
                    distance_x <= nearest + _tie_slack(nearest, tie_tolerance)
                ]
                ybar_x[i] = float(np.mean(y[picked]))

        bracket = reuse**2 + 2.0 * reuse - reuse_sq if label == "ate" else reuse**2 - reuse_sq
        base = (
            float(np.sum((effects[focal] - coefficient) ** 2))
            + float(np.sum(xi2 * bracket))
        ) / n_focal**2

        if label == "ate":
            return base

        y1_tilde = np.where(d == 1.0, ytilde_same, ytilde_opposite)
        y0_tilde = np.where(d == 1.0, ytilde_opposite, ytilde_same)
        cov1 = np.where((d == 1.0)[:, None], cov_same, cov_opposite)
        cov0 = np.where((d == 1.0)[:, None], cov_opposite, cov_same)
        odds = score / (1.0 - score)

        c_vector = (
            cov_design * (hetprobit_density * (y1_tilde - y0_tilde - coefficient))[:, None]
        ).sum(axis=0) / n_focal
        c_vector += (
            hetprobit_density[:, None] * cov1 + (hetprobit_density * odds)[:, None] * cov0
        ).sum(axis=0) / n_focal

        d_vector = (
            cov_design
            * (hetprobit_density * ((2.0 * d - 1.0) * (y - ybar_x) - coefficient))[:, None]
        ).sum(axis=0) / n_focal

        vcov = hetprobit_vcov
        return float(
            base - float(c_vector @ vcov @ c_vector) + float(d_vector @ vcov @ d_vector)
        )

    def _iid_variance() -> float:
        """``vce(iid)``: the homoskedastic variance.

        MEASURED on nsw_dw against StataNow 19.5 (residual < 1e-15 for all three estimands):

            sigma2_hat = (1 / (2 * N_focal)) * sum_i mean_{j in J_i} (pair_ij - coef)^2
            V = [ sum_focal (eff_i - coef)^2 + sigma2_hat * sum_j bracket_j ] / N_focal^2

        with ``bracket = k^2 - k'`` for atet/atc and ``k^2 + 2k - k'`` for ate. The focal set is the
        estimand's own arm (ate: every observation). No first-stage correction applies -- measured:
        identical with and without ``nocorrection``.

        The mean over the MATCH SET inside each observation is the detail that took many rounds to
        find: it is NOT the same as squaring the averaged pair difference.
        """

        label = str(estimand).strip().lower()
        is_ate = label == "ate"
        if label == "atc":
            focal = controls
            divisor = float(controls.size)
        elif is_ate:
            focal = np.arange(y.size)
            divisor = float(y.size)
        else:
            focal = treated
            divisor = float(treated.size)

        # match sets and per-observation effects, on the point-estimate neighbourhoods
        point_sets: dict[int, np.ndarray] = {}
        for index in focal:
            donors = controls if d[index] == 1.0 else treated
            gap = np.abs(score[donors] - score[index])
            kth = np.partition(gap, min(nneighbor, donors.size) - 1)[min(nneighbor, donors.size) - 1]
            picked = donors[gap <= kth + _tie_slack(kth, tie_tolerance)]
            point_sets[int(index)] = picked

        direction = np.where(d == 1.0, 1.0, -1.0)
        effects = np.array([
            direction[index] * (float(y[index]) - float(np.mean(y[point_sets[int(index)]])))
            for index in focal
        ])
        coefficient = float(np.mean(effects))

        # sigma2_hat: average INSIDE each match set, then across focal observations
        inside = np.empty(focal.size, dtype=float)
        for position, index in enumerate(focal):
            picked = point_sets[int(index)]
            pair = direction[index] * (float(y[index]) - y[picked])
            inside[position] = float(np.mean((pair - coefficient) ** 2))
        sigma2 = float(np.sum(inside) / (2.0 * focal.size))

        k_ctrl = np.zeros(y.size, dtype=float)
        k_prime = np.zeros(y.size, dtype=float)
        for index in focal:
            picked = point_sets[int(index)]
            share = 1.0 / picked.size
            for member in picked:
                k_ctrl[member] += share
                k_prime[member] += share * share

        bracket = k_ctrl**2 + 2.0 * k_ctrl - k_prime if is_ate else k_ctrl**2 - k_prime
        return float(
            (np.sum((effects - coefficient) ** 2) + sigma2 * np.sum(bracket)) / divisor**2
        )

    def _robust_variance() -> float:
        """ATE keeps the verified causal.pdf:549 formula; ATET and ATC use their own branches."""

        if str(tmodel).strip().lower() == "hetprobit":
            return _hetprobit_variance()
        if str(vce).strip().lower() == "iid":
            return _iid_variance()
        label = str(estimand).strip().lower()
        if label == "atet":
            return _atet_robust_variance()
        if label == "atc":
            return _atc_robust_variance()
        return _ate_robust_variance()

    def _atc_robust_variance() -> float:
        """The variance of the average treatment effect on the CONTROLS.

        The mirror of the ATET with the arms swapped: the queries are the controls, the donors are
        the treated, the individual effect is ``matched - own``, and the divisor is ``n0``.

        Verified against Stata on nsw_dw:
            base (``nocorrection``)  819680.7096   (Stata 819680.7097)
            adjustment              -3430.37       (grid: divisor n0, weight p/(1-p),
                                                   -c'Ic + g'Ig with the gradient built from
                                                   (2t-1), error 0.00)
            default                 816250.3425   (Stata 816250.3425)
        """

        n_control = float(controls.size)
        omega_point: list[np.ndarray] = []
        effects = np.zeros(y.size, dtype=float)
        for index in controls:
            gap = np.abs(score[treated] - score[index])
            picked = treated[gap <= gap.min() + _tie_slack(gap.min(), tie_tolerance)]
            if caliper is not None:
                picked = picked[
                np.abs(score[index] - score[picked]) <= caliper + _tie_slack(caliper, tie_tolerance)
            ]
            omega_point.append(picked)
            if picked.size:
                effects[index] = float(np.mean(y[picked])) - float(y[index])
        atc_value = float(np.mean([effects[i] for i in controls]))

        k_treated = np.zeros(y.size, dtype=float)
        k_prime_treated = np.zeros(y.size, dtype=float)
        for picked in omega_point:
            if picked.size == 0:
                continue
            weight = 1.0 / picked.size
            for member in picked:
                k_treated[member] += weight
                k_prime_treated[member] += weight * weight

        # xi^2 uses the same-arm H_2 neighbourhood including self (only non-finite values filled).
        xi2 = np.zeros(y.size, dtype=float)
        for index in range(y.size):
            same = treated if index in set(int(v) for v in treated) else controls
            gap = np.abs(score[same] - score[index])
            picked = same[
                gap <= np.sort(gap)[min(int(nn_variance), same.size) - 1]
                + _tie_slack(np.sort(gap)[min(int(nn_variance), same.size) - 1], tie_tolerance)
            ]
            if picked.size >= 2:
                xi2[index] = float(np.var(y[picked], ddof=1))
        finite = np.isfinite(xi2)
        if finite.any():
            xi2[~finite] = float(np.mean(xi2[finite]))

        bracket = k_treated**2 - k_prime_treated
        # Only the controls carry the individual effect.
        squared = np.zeros(y.size, dtype=float)
        for index in controls:
            squared[index] = (effects[index] - atc_value) ** 2
        base = float((np.sum(squared) + np.sum(xi2 * bracket)) / n_control**2)
        if psm_adjustment:
            return base + _psm_adjustment()
        return base




    # Reverse map: which treated units used each control, in treated order.
    used_by_control: dict[int, list[int]] = {}
    for treated_row, ids in matched_by_row.items():
        for identifier in ids:
            used_by_control.setdefault(identifier - 1, []).append(treated_row + 1)

    matched_ids = None
    if generate is not None:
        if not isinstance(generate, str) or not generate.isidentifier():
            raise ConsistencyError(
                f"teffects psmatch: generate({generate!r}) must be a valid variable-name stub"
            )
        # The width is the largest OWN match set; a control's reuse count does not widen the
        # output. Verified: nsw_dw `atet nn(4)` creates 11 variables (the largest treated own set)
        # while control 433 is reused by 12 treated units -- folding that in gave 12 columns.
        width = max((len(v) for v in matched_by_row.values()), default=0)
        matched_ids = np.zeros((y.size, max(width, 1)), dtype=np.int64)
        # EVERY row writes its OWN match set, ordered by distance. Stata's `gen()` for a control
        # under `atet nn(4)` (nsw_dw row 433) is [152 156 155 166] -- that row's own 4 nearest
        # treated -- not the 12 treated units that happened to reuse it.
        for row in range(y.size):
            own = matched_by_row.get(row)
            if own is None:
                donors = treated if d[row] == 0.0 else controls
                gap = np.abs(score[donors] - score[row])
                kth = np.partition(gap, min(nneighbor, donors.size) - 1)[
                    min(nneighbor, donors.size) - 1
                ]
                own = [int(v) + 1 for v in donors[gap <= kth + _tie_slack(kth, tie_tolerance)]]
            ordered = sorted(own, key=lambda v: abs(score[v - 1] - score[row]))
            matched_ids[row, : len(ordered)] = ordered

    robust_variance = _robust_variance() if variance else float("nan")
    # `osample` is the marker the caliper pass computed; `overlap_violations` mirrors it for
    # backwards compatibility.
    overlap_marker = out_of_sample.astype(bool).copy()
    label = str(estimand).strip().lower()
    chosen = {"ate": ate, "atet": atet, "atc": atc}.get(label, ate)
    # Stata's `level()` uses the normal quantile qnorm((1 + level/100)/2); the 95% default is
    # 1.959963984540054, which this replaces.
    critical = float(stats.norm.ppf(0.5 + 0.5 * float(level)))
    return PsmatchResults(
        ate=chosen,
        atet=atet,
        atc=atc,
        estimand=str(estimand).strip().lower(),
        nobs=int(y.size),
        treated=int(treated.size),
        controls=int(controls.size),
        nneighbor=nneighbor,
        matches_min=int(min(match_counts)),
        matches_max=int(max(match_counts)),
        outcome=str(outcome or ""),
        caliper=float("nan") if caliper is None else caliper,
        # The AI-robust SE is now wired for both estimands. The ATET formula is derived and
        # verified on 18 controlled datasets (scale 1.000000, residual 0.000000) and lands
        # within 0.4% of Stata on nsw_dw+cps_controls; the ATE formula is the causal.pdf:549
        # form, exact to 3e-8 on the 300-row fixture.
        se=float(np.sqrt(robust_variance)) if robust_variance > 0 else float("nan"),
        z=(float(chosen / np.sqrt(robust_variance)) if robust_variance > 0 else float("nan")),
        pvalue=(
            float(2.0 * stats.norm.sf(abs(chosen / np.sqrt(robust_variance))))
            if robust_variance > 0 and not nopvalues
            else float("nan")
        ),
        ci_lower=(
            float(chosen - critical * np.sqrt(robust_variance))
            if robust_variance > 0 and not noci
            else float("nan")
        ),
        ci_upper=(
            float(chosen + critical * np.sqrt(robust_variance))
            if robust_variance > 0 and not noci
            else float("nan")
        ),
        level=float(level),
        noci=bool(noci),
        nopvalues=bool(nopvalues),
        pstolerance=float(pstolerance),
        # A boolean mask: `~result.osample` must be logical negation. An integer array would turn
        # that into bitwise ~ and yield -479 instead of the complement.
        treatment=np.asarray(d, dtype=float).copy(),
        covariates=np.asarray(x, dtype=float).copy(),
        covariate_names=(
            list(covariate_names) if covariate_names else None
        ),
        osample=np.asarray(_violations, dtype=bool) | np.asarray(overlap_marker, dtype=bool),
        caliper_notice=caliper_notice,
        overlap_violations=(
            np.asarray(_violations, dtype=bool) | np.asarray(overlap_marker, dtype=bool)
        ),
        matched_ids=matched_ids,
        propensity_score=np.asarray(score, dtype=float).copy(),
        robust_variance=robust_variance,
    )
