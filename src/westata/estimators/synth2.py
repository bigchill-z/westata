"""
    ``synth2``: Stata's synthetic-control wrapper, non-graphics feature set.

    ``synth2`` (v2.1.0, Yan & Chen) is a WRAPPER around ``synth``: it contains
    no optimiser of its own. All estimation is delegated to
    :func:`westata.synth` (``synth2.ado:157/269/417/516``). What it adds is
    post-processing, permutation inference and robustness analysis: fit
    statistics ``e(rmse)/e(r2)/e(att)``, a 6-column covariate balance table
    ``e(bal)``, non-zero unit weights ``e(U_wt)`` and V diagonal ``e(V_wt)``,
    in-space placebo (fake units) with MSPE and pointwise p-values, in-time
    placebo (fake treatment times, no inference), and leave-one-out
    robustness over positive-weight donors with min/max envelopes.

    Graphics, ``savegraph()``/``show()``/``graphlist``/``e(graph)`` and the
    Stata ``frame()``/``symbol()`` result-dataset mechanism are deliberately
    not ported; results are exposed as attributes of :class:`Synth2Results`.

    Notes
    -----
    Stata correspondence: ``synth2`` (``synth2.ado``). Evidence grade E2 by
    quantity: the underlying ``synth`` is itself E2 (rank-deficient QP) and
    placebo/LOO re-run it many times, so differences accumulate. Formulas are
    transcribed verbatim from the ado; each measured gap is recorded in
    ``tests/conformance/registry.yml``. No bit-for-bit match is claimed.
    
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError
from westata.estimators.synth import SynthResults, synth
from westata.results.serialisation import ResultSerialisation

__all__ = ["Synth2Results", "synth2"]

#: Stata stores an absent ``e()`` matrix as this 1x1 missing sentinel.
_STATA_MISSING = 8.98846567431158e307


# --------------------------------------------------------------------------- #
# Result object -- a frozen dataclass, NOT StataResults (no e(b)/e(V))
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Synth2Results(ResultSerialisation):
    """
    Outcome of :func:`synth2` / :meth:`Synth2.fit` (Stata ``synth2``).

    Field names mirror Stata's ``e()`` verbatim. ``synth2`` calls
    ``ereturn clear`` (``synth2.ado:330``) and therefore does NOT expose
    ``synth``'s ``e(Y_synthetic)``/``e(V_matrix)`` etc. — only its own surface
    below, plus ``synth_result`` for callers needing the raw fit.

    Attributes
    ----------
    N, T, T0, T1, K, J : int
        Observations, total/pre/post periods, covariates, and units
        (``e(N)``, ``e(T)``, ``e(T0)``, ``e(T1)``, ``e(K)``, ``e(J)``).
    rmse, r2, att : float
        Root mean squared error, R-squared, and post-period average treatment
        effect on the treated (``e(rmse)``, ``e(r2)``, ``e(att)``).
    bal : numpy.ndarray
        K x 6 covariate balance table (``e(bal)``): Vweight, Treated,
        Synthetic, BiasSyntheticControl, AverageControl, BiasAverageControl.
    U_wt, V_wt : numpy.ndarray
        Non-zero unit weights ``(n_pos) x 1`` and K x K diagonal predictor
        weights (``e(U_wt)``, ``e(V_wt)``).
    mspe, pval : numpy.ndarray or None
        In-space placebo MSPE table ``(1+P) x 4`` and pointwise p-values
        ``T1 x 4``; ``None`` unless in-space placebo was requested.
    Y_treated, Y_synthetic, time_index : numpy.ndarray or None
        Outcome paths and their time index.
    placebo_probability, placebo_removed, mspe_names, time_placebo : optional
        In-space placebo probability, removed fake units, names, and the
        in-time placebo trajectories keyed by fake treatment time.
    loo_min, loo_max, loo_effect_min, loo_effect_max : numpy.ndarray or None
        Leave-one-out min/max envelopes for the synthetic path and effect.
    loo_n_runs, loo_units : int, tuple
        Number of LOO re-estimations and donors excluded.
    synth_result : SynthResults or None
        The underlying ``synth`` fit.
    method : str, default='regression'
        V path inherited from ``synth``. Enum source: n/a (the four
        literal values ``regression``/``customV``/``nested``/``allopt``;
        no module-level constant table).
    numerically_inactive : tuple of str
        Options recorded but not changing any number.
    gap : property -> numpy.ndarray
        Treatment effect path ``Y_treated - Y_synthetic``.

    See Also
    --------
    synth2, Synth2 : Compute this result.

    Notes
    -----
    Mirrors ``synth2``; E2 by quantity (see module docstring). No fabricated
    inference or graphical output is stored.

    Examples
    --------
    Pseudocode (not executed)::

        res = Synth2.from_variables(data, unit="state", time="year", depvar="y",
                                    predictors=["x"], trunit=3, trperiod=1988).fit()
        res.rmse, res.att   # Stata: synth2 y x, ... -> e(rmse)/e(att)
    
    """

    # e() scalars (synth2.ado:350-358)
    N: int
    T: int
    T0: int
    T1: int
    K: int
    J: int
    rmse: float
    r2: float
    att: float

    # e() matrices
    bal: np.ndarray                     # K x 6
    U_wt: np.ndarray                    # (n_pos) x 1
    V_wt: np.ndarray                    # K x K diagonal
    mspe: np.ndarray | None = None      # (1+P) x 4, in-space placebo only
    pval: np.ndarray | None = None      # T1 x 4, in-space placebo only

    # trajectories
    Y_treated: np.ndarray | None = None
    Y_synthetic: np.ndarray | None = None
    time_index: np.ndarray | None = None

    # placebo
    placebo_probability: float | None = None
    placebo_removed: tuple[Any, ...] = ()
    mspe_names: tuple[str, ...] = ()
    time_placebo: dict[float, dict[str, np.ndarray]] = field(default_factory=dict)

    # leave-one-out
    loo_min: np.ndarray | None = None
    loo_max: np.ndarray | None = None
    loo_effect_min: np.ndarray | None = None
    loo_effect_max: np.ndarray | None = None
    loo_n_runs: int = 0
    loo_units: tuple[Any, ...] = ()

    # audit
    synth_result: SynthResults | None = None
    method: str = "regression"
    numerically_inactive: tuple[str, ...] = ()

    @property
    def gap(self) -> np.ndarray:
        """
    Treatment effect path ``Y_treated - Y_synthetic`` (Stata ``synth2``).

    Returns
    -------
    numpy.ndarray
        Treatment effect path; raises ``AttributeError`` when trajectories
        were not stored.

    Notes
    -----
    Mirrors ``synth2``'s gap; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.gap   # Stata: synth2 gap after synth2
    
        """
        if self.Y_treated is None or self.Y_synthetic is None:
            raise AttributeError("trajectories not available")
        return self.Y_treated - self.Y_synthetic

    def summary(self, style: str = "stata") -> str:
        """
    A compact Stata-style summary (no fabricated inference).

    Parameters
    ----------
    style : str, default='stata'
        Accepted for interface parity; the report is Stata-style regardless.
        No module-level style enum.

    Returns
    -------
    str
        Stata-style table of fit statistics and optional placebo/LOO rows.

    Notes
    -----
    Mirrors ``synth2``'s printed output; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.summary()   # Stata: synth2 output table
    
        """
        lines = [
            "synth2 -- Synthetic Control with Robustness Tests",
            "-" * 60,
            f"{'Treated Unit':<28}{self.synth_result.treated_unit if self.synth_result else ''}",
            f"{'Treatment Period':<28}{self.synth_result.treatment_period if self.synth_result else ''}",
            f"{'Number of Control Units':<28}{self.J}",
            f"{'Number of Covariates':<28}{self.K}",
            f"{'Root Mean Squared Error':<28}{self.rmse:.7f}",
            f"{'R-squared':<28}{self.r2:.7f}",
            f"{'ATT (post-period mean effect)':<32}{self.att:.7f}",
        ]
        if self.mspe is not None:
            lines += ["-" * 60, "In-space placebo (MSPE ratio table):",
                      f"  {'Unit':<20}{'PreMSPE':>12}{'PostMSPE':>12}"
                      f"{'Post/Pre':>12}{'Fake/Treated':>14}"]
            names = self.mspe_names or tuple(str(i) for i in range(len(self.mspe)))
            for name, row in zip(names, self.mspe):
                lines.append(
                    f"  {str(name):<20}{row[0]:>12.4f}{row[1]:>12.4f}"
                    f"{row[2]:>12.4f}{row[3]:>14.4f}"
                )
            if self.placebo_probability is not None:
                lines.append(
                    f"  Probability of a ratio >= treated's: "
                    f"{self.placebo_probability:.4f}"
                )
        if self.loo_min is not None:
            lines += ["-" * 60,
                      f"Leave-one-out: {self.loo_n_runs} re-estimations "
                      "(positive-weight donors only)"]
        lines.append("-" * 60)
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.summary()


# --------------------------------------------------------------------------- #
# placebo option parsing (synth2_placebo syntax: syn2.ado:378-390)
# --------------------------------------------------------------------------- #
def _parse_placebo(spec: str, trperiod: float, all_periods: list[float],
                   control_units: list[Any]) -> dict[str, Any]:
    """Parse a ``placebo(...)`` string into its sub-options.

    Accepted: ``unit`` / ``unit(.)`` / ``unit(1 2 3)``, ``period(1985)``,
    ``cut(2)``/``cutoff(2)``, and combinations.  ``show``/``nofigure`` are
    graphics-only and refused here (synth2.ado:476-479, 460).
    """

    spec = spec.strip()
    if not spec:
        raise ValueError("synth2: placebo string is empty")
    out: dict[str, Any] = {
        "unit": None, "period": None, "cutoff": None, "show": None,
    }
    for token in ("unit", "period", "cut", "cutoff", "show"):
        # match `name(...)` or bare `name`
        m = re.search(rf"\b{token}\s*\(([^)]*)\)", spec)
        bare = re.search(rf"(?<!\(){token}(?!\s*\()", spec)
        if m:
            raw = m.group(1).strip()
        elif bare and token in ("unit",):
            raw = "."           # bare `unit` -> `unit(.)` (synth2.ado:252)
        elif bare:
            raise ValueError(
                f"synth2: placebo({token}) requires a value, e.g. "
                f"placebo({token}(...))"
            )
        else:
            continue
        if token == "show":
            raise UnsupportedError(
                "synth2: placebo(show()) is graphics-only and out of scope"
            )
        if token in ("cut", "cutoff"):
            try:
                out["cutoff"] = float(raw)
            except ValueError as exc:
                raise ValueError(
                    f"synth2: placebo cutoff must be a number, got {raw!r}"
                ) from exc
            if out["cutoff"] < 1:
                raise ValueError("synth2: placebo cutoff must be >= 1")
        elif token == "unit":
            if raw == "." or raw == "":
                out["unit"] = list(control_units)   # all controls
            else:
                try:
                    out["unit"] = [float(x) for x in raw.split()]
                except ValueError as exc:
                    raise ValueError(
                        f"synth2: placebo unit list invalid: {raw!r}"
                    ) from exc
                unknown = [u for u in out["unit"] if u not in control_units]
                if unknown:
                    raise ValueError(
                        f"synth2: placebo unit(s) not in the donor pool: {unknown}"
                    )
        elif token == "period":
            try:
                vals = [float(x) for x in raw.split()]
            except ValueError as exc:
                raise ValueError(
                    f"synth2: placebo period list invalid: {raw!r}"
                ) from exc
            for v in vals:
                if v >= trperiod:
                    raise ValueError(
                        f"synth2: placebo period {v:g} must be < trperiod "
                        f"({trperiod:g}) (synth2.ado:389,505-510)"
                    )
                if v not in all_periods:
                    raise ValueError(
                        f"synth2: placebo period {v:g} not in the time variable"
                    )
            out["period"] = vals
    # Reject unknown keys so a typo cannot silently disable inference.
    known = {"unit", "period", "cut", "cutoff"}
    stripped = re.sub(r"\b(unit|period|cut|cutoff|show)\s*\([^)]*\)", "", spec)
    stripped = re.sub(r"\bunit\b", "", stripped).strip(" ,")
    leftovers = [w for w in re.split(r"[\s,]+", stripped) if w]
    if leftovers:
        raise ValueError(
            f"synth2: unknown placebo sub-option(s): {leftovers}"
        )
    if out["unit"] is None and out["period"] is None:
        raise ValueError(
            "synth2: placebo() must request unit and/or period, e.g. "
            "placebo('unit') or placebo('period(1985)')"
        )
    return out


# --------------------------------------------------------------------------- #
# Public estimator
# --------------------------------------------------------------------------- #
class Synth2:
    """
    ``synth2`` — synthetic control with placebo/leave-one-out machinery (Stata).

    Class form of :func:`westata.synth2` (R2.7). Stata passes the variables as
    options, so construction goes through :meth:`from_variables` (R3.2).
    ``fit()`` takes no ``cov_type``: ``synth2`` reports placebo-based
    inference, not a ``vce()`` switch (R1.5).

    Attributes
    ----------
    unit, time : str
        Panel-unit and time column names.
    depvar, predictors : str, list of str
        Outcome variable and predictor list.
    trunit, trperiod : object, float
        Treated unit and treatment period.
    counit, ctrlunit : sequence or None
        Donor / control-unit restrictions.
    preperiod, postperiod, xperiod, mspeperiod : sequence or None
        Time windows for fitting and evaluation.
    customV : sequence or None
        Optional predictor-weight matrix.
    placebo : str or None
        Placebo type (``placebo()``); ``None`` disables it.
    loo : bool
        Leave-one-out estimation switch.
    nested, allopt : bool
        Optimizer-path switches forwarded to ``synth``.
    margin, maxiter, sigf, bound : float, int, int, float
        Optimizer settings.
    figure, nofigure, savegraph, symbol, frame, show : optional
        Plot-control options mirrored from ``synth2``.
    model_name : str
        ``'synth2'``.

    Notes
    -----
    Stata correspondence: ``synth2`` (``synth2.ado``). See the module
    docstring for the E2 evidence grading and transcribed formulas.

    Examples
    --------
    Pseudocode (not executed)::

        m = Synth2.from_variables(data, unit="state", time="year", depvar="y",
                                  predictors=["x"], trunit=3, trperiod=1988, loo=True)
        m.fit()   # Stata: synth2 y x, unit(state) time(year) trunit(3) trperiod(1988) loo
    
    """

    model_name = "synth2"

    def __init__(
        self,
        data: Any,
        unit: str,
        time: str,
        depvar: str,
        predictors: Sequence[str],
        trunit: Any,
        trperiod: float,
        counit: Sequence[Any] | None = None,
        ctrlunit: Sequence[Any] | None = None,
        preperiod: Sequence[float] | None = None,
        postperiod: Sequence[float] | None = None,
        xperiod: Sequence[float] | None = None,
        mspeperiod: Sequence[float] | None = None,
        customV: Sequence[float] | None = None,
        nested: bool = False,
        allopt: bool = False,
        margin: float = 0.005,
        maxiter: int = 1000,
        sigf: int = 12,
        bound: float = 10,
        placebo: str | None = None,
        loo: bool = False,
        figure: bool = False,
        nofigure: bool = False,
        savegraph: str | None = None,
        symbol: int = 1,
        frame: str | None = None,
        show: int | None = None,
    ) -> None:
        self._data = data
        self.unit = unit
        self.time = time
        self.depvar = depvar
        self.predictors = predictors
        self.trunit = trunit
        self.trperiod = trperiod
        self.counit = counit
        self.ctrlunit = ctrlunit
        self.preperiod = preperiod
        self.postperiod = postperiod
        self.xperiod = xperiod
        self.mspeperiod = mspeperiod
        self.customV = customV
        self.nested = nested
        self.allopt = allopt
        self.margin = margin
        self.maxiter = maxiter
        self.sigf = sigf
        self.bound = bound
        self.placebo = placebo
        self.loo = loo
        self.figure = figure
        self.nofigure = nofigure
        self.savegraph = savegraph
        self.symbol = symbol
        self.frame = frame
        self.show = show

    @classmethod
    def from_variables(
        cls,
        data: Any,
        *,
        unit: str,
        time: str,
        depvar: str,
        predictors: Sequence[str],
        trunit: Any,
        trperiod: float,
        counit: Sequence[Any] | None = None,
        ctrlunit: Sequence[Any] | None = None,
        preperiod: Sequence[float] | None = None,
        postperiod: Sequence[float] | None = None,
        xperiod: Sequence[float] | None = None,
        mspeperiod: Sequence[float] | None = None,
        customV: Sequence[float] | None = None,
        nested: bool = False,
        allopt: bool = False,
        margin: float = 0.005,
        maxiter: int = 1000,
        sigf: int = 12,
        bound: float = 10,
        placebo: str | None = None,
        loo: bool = False,
        figure: bool = False,
        nofigure: bool = False,
        savegraph: str | None = None,
        symbol: int = 1,
        frame: str | None = None,
        show: int | None = None,
    ) -> "Synth2":
        """
    Build a ``synth2`` estimator from a frame and column names.

    Parameters
    ----------
    data : pandas.DataFrame
        Long panel with the named columns.
    unit : str
    time : str
    depvar : str
        Panel-unit, time and outcome column names.
    predictors : sequence of str
        Predictor columns (Stata's varlist).
    trunit : object
        Treated unit (Stata ``trunit()``).
    trperiod : float
        Treatment period (Stata ``trperiod()``).
    counit : sequence of object or None, optional
    ctrlunit : sequence of object or None, optional
        Donor pool; the two Stata spellings cannot both be given.
    preperiod : sequence of float or None, optional
    postperiod : sequence of float or None, optional
    xperiod : sequence of float or None, optional
    mspeperiod : sequence of float or None, optional
        Period lists (Stata options); ``postperiod``'s first element must be
        ``trperiod``.
    customV : sequence of float or None, optional
        User-supplied predictor weights; not forwarded to placebo re-fits.
    nested : bool, default=False
    allopt : bool, default=False
        Algorithm-equivalent outer V search inherited from ``synth`` (E2).
    margin : float, int, int, float
    maxiter : float, int, int, float
    sigf : float, int, int, float
    bound : float, int, int, float
        QP-plugin settings (defaults 0.005, 1000, 12, 10); recorded.
    placebo : str or None, optional
        Stata ``placebo(unit period() cut())`` sub-options as one string;
        ``show`` is graphics-only and refused.
    loo : bool, default=False
        Leave-one-out robustness over positive-weight donors (Stata ``loo``).
    figure : graphics-only
    nofigure : graphics-only
    savegraph : graphics-only
    symbol : graphics-only
    frame : graphics-only
    show : graphics-only
        Accepted so the error is explicit; all refused as out of scope.

    Returns
    -------
    Synth2
        Constructed estimator.

    Notes
    -----
    Mirrors Stata's ``synth2`` syntax; see :class:`Synth2` for the E2 grading.

    Examples
    --------
    Pseudocode (not executed)::

        m = Synth2.from_variables(data, unit="u", time="t", depvar="y", predictors=["x"],
                                  trunit=1, trperiod=2000, placebo="unit")
        m.fit()   # Stata: synth2 y x, unit(u) time(t) trunit(1) trperiod(2000) placebo(unit)
    
        """

        table = data
        columns = [depvar, *list(predictors)]
        missing = [name for name in columns if name not in table.columns]
        if missing:
            raise ConsistencyError(f"synth2: column(s) {missing} not found in data")
        return cls(
            table,
            unit,
            time,
            depvar,
            predictors,
            trunit,
            trperiod,
            counit=counit,
            ctrlunit=ctrlunit,
            preperiod=preperiod,
            postperiod=postperiod,
            xperiod=xperiod,
            mspeperiod=mspeperiod,
            customV=customV,
            nested=nested,
            allopt=allopt,
            margin=margin,
            maxiter=maxiter,
            sigf=sigf,
            bound=bound,
            placebo=placebo,
            loo=loo,
            figure=figure,
            nofigure=nofigure,
            savegraph=savegraph,
            symbol=symbol,
            frame=frame,
            show=show,
        )

    def fit(self) -> Synth2Results:
        """
    Estimate. No ``cov_type`` — see the class docstring.

        Parameters
        ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    Synth2Results
        Fit statistics, balance table, weights and optional placebo/LOO
        results.

    Notes
    -----
    Mirrors ``synth2``. Frequency weights expand the sample as measured;
    pweights are refused by Stata here. See the module docstring for E2.

    Examples
    --------
    Pseudocode (not executed)::

        res = Synth2.from_variables(data, unit="u", time="t", depvar="y",
                                    predictors=["x"], trunit=1, trperiod=2000).fit()
        res.bal   # Stata: synth2 ... -> e(bal)
    
        """

        return _synth2_impl(
            self._data,
            unit=self.unit,
            time=self.time,
            depvar=self.depvar,
            predictors=self.predictors,
            trunit=self.trunit,
            trperiod=self.trperiod,
            counit=self.counit,
            ctrlunit=self.ctrlunit,
            preperiod=self.preperiod,
            postperiod=self.postperiod,
            xperiod=self.xperiod,
            mspeperiod=self.mspeperiod,
            customV=self.customV,
            nested=self.nested,
            allopt=self.allopt,
            margin=self.margin,
            maxiter=self.maxiter,
            sigf=self.sigf,
            bound=self.bound,
            placebo=self.placebo,
            loo=self.loo,
            figure=self.figure,
            nofigure=self.nofigure,
            savegraph=self.savegraph,
            symbol=self.symbol,
            frame=self.frame,
            show=self.show,
        )


def synth2(
    data: Any,
    *,
    unit: str,
    time: str,
    depvar: str,
    predictors: Sequence[str],
    trunit: Any,
    trperiod: float,
    counit: Sequence[Any] | None = None,
    ctrlunit: Sequence[Any] | None = None,
    preperiod: Sequence[float] | None = None,
    postperiod: Sequence[float] | None = None,
    xperiod: Sequence[float] | None = None,
    mspeperiod: Sequence[float] | None = None,
    customV: Sequence[float] | None = None,
    nested: bool = False,
    allopt: bool = False,
    margin: float = 0.005,
    maxiter: int = 1000,
    sigf: int = 12,
    bound: float = 10,
    placebo: str | None = None,
    loo: bool = False,
    # Graphics-only options: accepted as keywords so the error is explicit.
    figure: bool = False,
    nofigure: bool = False,
    savegraph: str | None = None,
    symbol: int = 1,
    frame: str | None = None,
    show: int | None = None,
    **unsupported: Any,
) -> Synth2Results:

    """
    Fit Stata's ``synth2`` — deprecated thin wrapper over :class:`Synth2`.

    ``synth2 depvar predictors, unit() time() trunit() trperiod()`` with the
    placebo/leave-one-out machinery. Emits a ``DeprecationWarning``; use
    ``Synth2.from_variables`` instead.

    Parameters
    ----------
    data : pandas.DataFrame
        Long panel with the named columns.
    unit : str
        Panel-unit column (Stata ``unit()``).
    time : str
        Time column (Stata ``time()``).
    depvar : str
        Outcome column (Stata's depvar).
    predictors : sequence of str
        Predictor columns (Stata's varlist).
    trunit : object
        Treated unit (Stata ``trunit()``).
    trperiod : float
        Treatment period (Stata ``trperiod()``).
    counit : sequence of object or None, optional
        Donor pool, one Stata spelling (``counit()``).
    ctrlunit : sequence of object or None, optional
        Donor pool, the other Stata spelling (``ctrlunit()``); cannot be
        combined with ``counit``.
    preperiod : sequence of float or None, optional
        Pre-treatment periods (Stata ``preperiod()``).
    postperiod : sequence of float or None, optional
        Post-treatment periods, first equal to ``trperiod`` (Stata
        ``postperiod()``).
    xperiod : sequence of float or None, optional
        Predictor-averaging periods (Stata ``xperiod()``).
    mspeperiod : sequence of float or None, optional
        MSPE periods (Stata ``mspeperiod()``).
    customV : sequence of float or None, optional
        User-supplied predictor weights (Stata ``customV()``).
    nested : bool, default=False
        Algorithm-equivalent outer V search (Stata ``nested``; E2).
    allopt : bool, default=False
        Multi-start outer V search (Stata ``allopt``; E2).
    margin : float, default=0.005
        QP-plugin convergence margin from ``synth.ado``.
    maxiter : int, default=1000
        QP/plugin iteration cap.
    sigf : int, default=12
        QP-plugin significance setting.
    bound : float, default=10
        QP-plugin bound setting.
    placebo : str or None, optional
        Stata ``placebo(unit period() cut())`` sub-options; ``show`` is
        graphics-only and refused.
    loo : bool, default=False
        Leave-one-out robustness over positive-weight donors (Stata ``loo``).
    figure : bool, default=False
        Graphics-only; refused as out of scope.
    nofigure : bool, default=False
        Graphics-only; refused as out of scope.
    savegraph : str or None, optional
        Graphics-only; refused as out of scope.
    symbol : int, default=1
        Graphics/frame-only; any value other than 1 is refused.
    frame : str or None, optional
        Graphics/frame-only; refused as out of scope.
    show : int or None, optional
        Graphics-only; refused as out of scope.
    **unsupported
        Rejected with ``UnsupportedError`` so a typo cannot silently change
        the fit.

    Returns
    -------
    Synth2Results
        The ``synth2`` result surface.

    Raises
    ------
    UnsupportedError
        Graphics/frame options, unsupported placebo sub-options or unknown
        keywords.

    Notes
    -----
    Mirrors ``synth2`` (``synth2.ado``). E2 by quantity; deprecated wrapper —
    no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res = synth2(data, unit="u", time="t", depvar="y", predictors=["x"],
                     trunit=1, trperiod=2000)
        res.att   # Stata: synth2 y x, unit(u) time(t) trunit(1) trperiod(2000)
    
    """
    import warnings as _warnings
    _warnings.warn(
        "westata.synth2() is deprecated (R-N5): use Synth2.from_variables() instead. "
        "The function wrapper will be removed in the next release.",
        DeprecationWarning,
        stacklevel=2,
    )


    return _synth2_impl(
        data,
        unit=unit,
        time=time,
        depvar=depvar,
        predictors=predictors,
        trunit=trunit,
        trperiod=trperiod,
        counit=counit,
        ctrlunit=ctrlunit,
        preperiod=preperiod,
        postperiod=postperiod,
        xperiod=xperiod,
        mspeperiod=mspeperiod,
        customV=customV,
        nested=nested,
        allopt=allopt,
        margin=margin,
        maxiter=maxiter,
        sigf=sigf,
        bound=bound,
        placebo=placebo,
        loo=loo,
        figure=figure,
        nofigure=nofigure,
        savegraph=savegraph,
        symbol=symbol,
        frame=frame,
        show=show,
        **unsupported,
    )


def _synth2_impl(
    data: Any,
    *,
    unit: str,
    time: str,
    depvar: str,
    predictors: Sequence[str],
    trunit: Any,
    trperiod: float,
    counit: Sequence[Any] | None = None,
    ctrlunit: Sequence[Any] | None = None,
    preperiod: Sequence[float] | None = None,
    postperiod: Sequence[float] | None = None,
    xperiod: Sequence[float] | None = None,
    mspeperiod: Sequence[float] | None = None,
    customV: Sequence[float] | None = None,
    nested: bool = False,
    allopt: bool = False,
    margin: float = 0.005,
    maxiter: int = 1000,
    sigf: int = 12,
    bound: float = 10,
    placebo: str | None = None,
    loo: bool = False,
    # Graphics-only options: accepted as keywords so the error is explicit.
    figure: bool = False,
    nofigure: bool = False,
    savegraph: str | None = None,
    symbol: int = 1,
    frame: str | None = None,
    show: int | None = None,
    **unsupported: Any,
) -> Synth2Results:
    """
    Fit Stata ``synth2``'s non-graphics feature set.

    Parameters mirror :meth:`Synth2.from_variables`; see that method for
    full descriptions. All optimisation is delegated to
    :func:`westata.synth`; see the module docstring and
    ``docs/superpowers/specs/2026-11-11-synth2-design.md`` for the
    per-quantity evidence grading and the exact ado formulas.

    Returns
    -------
    Synth2Results
        The ``synth2`` result surface with optional placebo/LOO tables.

    Raises
    ------
    UnsupportedError
        Graphics/frame/symbol options or unknown ``**unsupported`` keywords.
    ValueError, TypeError, ConsistencyError
        Invalid panel data or period specifications.

    Notes
    -----
    Mirrors ``synth2`` (``synth2.ado``); E2 per quantity, no bit-for-bit
    claim. Graphics-only options are compared with ``is True`` so
    ``True == 1`` cannot silently let a graphics flag through.

    Examples
    --------
    Pseudocode (not executed)::

        res = _synth2_impl(data, unit="u", time="t", depvar="y", predictors=["x"],
                           trunit=1, trperiod=2000, loo=True)
        res.loo_n_runs   # Stata: synth2 y x, ... loo
    
    """

    # --- refuse graphics / frame / symbol (explicit, not silent) ----------
    # NOTE: compare with `is True` / explicit values.  `True == 1` in Python,
    # so a naive `value not in (False, None, 1)` check silently lets
    # `figure=True` through -- a real bug caught by the RED test.
    if figure is True or nofigure is True:
        raise UnsupportedError(
            "synth2: figure/nofigure are graphics-only and out of scope "
            "(see the approved design spec). Results are exposed as "
            "Synth2Result attributes instead."
        )
    for flag, value in (
        ("savegraph", savegraph), ("frame", frame), ("show", show),
    ):
        if value is not None:
            raise UnsupportedError(
                f"synth2: option '{flag}' is graphics/frame-only and out of "
                "scope (see the approved design spec)."
            )
    if symbol != 1:
        raise UnsupportedError(
            "synth2: symbol() is a Stata frame naming option and out of scope."
        )
    if unsupported:
        raise UnsupportedError(
            f"synth2: unsupported option(s): {sorted(unsupported)}"
        )

    if not isinstance(data, pd.DataFrame):
        raise TypeError("synth2: data must be a pandas DataFrame")
    for col in (unit, time, depvar):
        if col not in data.columns:
            raise ValueError(f"synth2: column '{col}' not found in data")

    # --- Stata's row-deletion semantics (synth2.ado:79-120) --------------
    frame_df = data.copy()
    trperiod = float(trperiod)
    all_periods = sorted(float(t) for t in frame_df[time].dropna().unique())
    if trperiod not in all_periods:
        raise ValueError(
            f"synth2: trperiod={trperiod:g} is not present in the time variable"
        )
    # Stata's ``levelsof`` returns ascending ids (synth.ado:53); a year-major
    # long panel's first-appearance order is different and would mis-align the
    # placebo mspe rows.  Sort explicitly, exactly as ws.synth does.
    all_units = sorted(frame_df[unit].dropna().unique())
    if trunit not in all_units:
        raise ValueError(f"synth2: trunit={trunit!r} is not present in '{unit}'")

    if ctrlunit is not None and counit is not None:
        raise ValueError(
            "synth2: ctrlunit() and counit() cannot be specified together "
            "(synth2.ado:39-48)"
        )
    effective_counit = counit if counit is not None else ctrlunit
    if effective_counit is not None:
        unknown = [u for u in effective_counit if u not in all_units]
        if unknown:
            raise ValueError(f"synth2: counit contains unknown units: {unknown}")
        if trunit in effective_counit:
            raise ValueError("synth2: counit must not contain trunit")
        keep_units = [trunit, *effective_counit]
        frame_df = frame_df[frame_df[unit].isin(keep_units)].copy()
    control_units = [u for u in all_units if u != trunit]
    if effective_counit is not None:
        control_units = list(effective_counit)

    time_pre = [t for t in all_periods if t < trperiod]
    time_post = [t for t in all_periods if t >= trperiod]
    if preperiod is not None:
        req = [float(t) for t in preperiod]
        bad = [t for t in req if t >= trperiod or t not in time_pre]
        if bad:
            raise ValueError(
                f"synth2: preperiod must be < trperiod and present in the "
                f"data; invalid: {bad}"
            )
        frame_df = frame_df[frame_df[time].isin(req + time_post)].copy()
        time_pre = req
    if postperiod is not None:
        req = [float(t) for t in postperiod]
        if not req or req[0] != trperiod:
            raise ValueError(
                "synth2: postperiod's first element must equal trperiod "
                "(synth2.ado:107-111)"
            )
        bad = [t for t in req if t < trperiod or t not in time_post]
        if bad:
            raise ValueError(
                f"synth2: postperiod must be >= trperiod and present in the "
                f"data; invalid: {bad}"
            )
        frame_df = frame_df[frame_df[time].isin(time_pre + req)].copy()
        time_post = req
    time_all = [*time_pre, *time_post]
    if not time_pre or not time_post:
        raise ConsistencyError(
            "synth2: row filtering left no pre- or post-treatment periods"
        )

    # --- parse placebo ----------------------------------------------------
    placebo_opts = (
        _parse_placebo(placebo, trperiod, all_periods, control_units)
        if placebo else None
    )

    # --- shared kwargs for every ws.synth call ----------------------------
    synth_kw = dict(
        unit=unit, time=time, depvar=depvar, predictors=list(predictors),
        trunit=trunit, trperiod=trperiod, counit=effective_counit,
        xperiod=xperiod, mspeperiod=mspeperiod, customV=customV,
        nested=nested, allopt=allopt, margin=margin, maxiter=maxiter,
        sigf=sigf, bound=bound,
    )

    # --- main fit (synth2.ado:157) ----------------------------------------
    main = synth(frame_df, **synth_kw)
    Y_treated = main.Y_treated.copy()
    Y_synthetic = main.Y_synthetic.copy()
    effect = (Y_treated - Y_synthetic).ravel()
    tidx = main.time_index
    pre = tidx < trperiod
    post = ~pre

    # --- fit statistics (synth2.ado:640-647, 753) ------------------------
    rmse = float(main.RMSPE)
    mspe_pre = rmse ** 2
    mspe_post = float(np.mean(effect[post] ** 2))
    denom = float(np.sum((Y_synthetic.ravel()[pre]
                          - Y_synthetic.ravel()[pre].mean()) ** 2))
    r2 = 1.0 - float(np.sum(effect[pre] ** 2)) / denom if denom > 0 else float("nan")
    att = float(np.mean(effect[post]))

    # --- balance table (synth2.ado:174-183) -------------------------------
    Xbal = np.asarray(main.X_balance, dtype=float)
    treated_col = Xbal[:, 0]
    synth_col = Xbal[:, 1]
    avg_col = _average_control_means(
        frame_df, unit, time, depvar, predictors, trunit, xperiod,
        time_pre, all_periods,
    )
    bal = np.column_stack([
        np.diag(np.asarray(main.V_matrix, dtype=float)),   # Vweight
        treated_col,                                      # Treated
        synth_col,                                        # Synthetic value
        (synth_col / treated_col - 1) * 100,               # BiasSyntheticControl
        avg_col,                                          # Average Control value
        (avg_col / treated_col - 1) * 100,                 # BiasAverageControl
    ])

    # --- U_wt / V_wt (synth2.ado:673-690, 163) ---------------------------
    W = np.asarray(main.W_weights[:, 1], dtype=float)
    W_labels = list(main.W_weights[:, 0])
    pos = [(w, lab) for w, lab in zip(W, W_labels) if w > 0]
    pos.sort(key=lambda t: -t[0])
    U_wt = np.asarray([[w] for w, _ in pos], dtype=float)
    V_wt = np.asarray(main.V_matrix, dtype=float).copy()

    N = int(len(frame_df))
    T, T0, T1 = len(time_all), len(time_pre), len(time_post)
    K = len(predictors)
    J = len(control_units) + 1        # e(J) counts ALL units (ado:355)

    mspe = None
    pval = None
    mspe_names: tuple[str, ...] = ()
    probability = None
    removed: tuple[Any, ...] = ()
    time_placebo: dict[float, dict[str, np.ndarray]] = {}

    # --- in-space placebo (synth2.ado:409-459, Mata :935-960) -----------
    if placebo_opts is not None and placebo_opts["unit"] is not None:
        mspe, pval, mspe_names, probability, removed = _in_space_placebo(
            frame_df, synth_kw, placebo_opts, main,
            Y_treated, Y_synthetic, effect, tidx, pre, post, trperiod,
            mspe_pre, mspe_post, trunit,
        )

    # --- in-time placebo (synth2.ado:502-552), NO inference --------------
    if placebo_opts is not None and placebo_opts["period"] is not None:
        for fake_t in placebo_opts["period"]:
            kw = dict(synth_kw)
            kw["trperiod"] = fake_t
            # Stata passes the SAME xperiod/mspeperiod (synth2.ado:516).
            r = synth(frame_df, **kw)
            time_placebo[fake_t] = {
                "Y_treated": r.Y_treated.copy(),
                "Y_synthetic": r.Y_synthetic.copy(),
                "gap": (r.Y_treated - r.Y_synthetic).copy(),
                "time_index": r.time_index.copy(),
                "RMSPE": float(r.RMSPE),
            }

    # --- leave-one-out (synth2.ado:261-299) -------------------------------
    loo_min = loo_max = loo_eff_min = loo_eff_max = None
    loo_n_runs = 0
    loo_units: tuple[Any, ...] = ()
    if loo:
        loo_min, loo_max, loo_eff_min, loo_eff_max, loo_n_runs, loo_units = \
            _leave_one_out(frame_df, synth_kw, main, U_wt, control_units)

    inactive = tuple(
        k for k, given in (
            ("sigf", sigf != 12), ("margin", margin != 0.005),
            ("bound", bound != 10),
        ) if given
    )

    return Synth2Results(
        N=N, T=T, T0=T0, T1=T1, K=K, J=J, rmse=rmse, r2=r2, att=att,
        bal=bal, U_wt=U_wt, V_wt=V_wt, mspe=mspe, pval=pval,
        Y_treated=Y_treated, Y_synthetic=Y_synthetic, time_index=tidx,
        placebo_probability=probability, placebo_removed=removed,
        mspe_names=mspe_names, time_placebo=time_placebo,
        loo_min=loo_min, loo_max=loo_max,
        loo_effect_min=loo_eff_min, loo_effect_max=loo_eff_max,
        loo_n_runs=loo_n_runs, loo_units=loo_units,
        synth_result=main, method=main.method,
        numerically_inactive=inactive,
    )


# --------------------------------------------------------------------------- #
# Internal helpers
# --------------------------------------------------------------------------- #
def _average_control_means(
    data: pd.DataFrame, unit: str, time: str, depvar: str,
    predictors: Sequence[str], trunit: Any,
    xperiod: Sequence[float] | None, time_pre: list[float],
    all_periods: list[float],
) -> np.ndarray:
    """``synth2_balance`` (synth2.ado:558-579): simple mean over CONTROL units.

    For each predictor, average over the same periods used for X (``xperiod``
    if given, else the pretreatment period), excluding the treated unit.
    Missing observations are ignored, matching Stata's ``sum``.
    """
    from westata.estimators.synth import _parse_predictors, _clean

    window = list(xperiod) if xperiod is not None else time_pre
    cols, windows, _ = _parse_predictors(list(predictors), window, all_periods)
    out = np.empty(len(cols), dtype=float)
    # Stata's synth2_balance (ado:574-575) uses EACH predictor's OWN period
    # window when it carries a `(period)` suffix; it is NOT restricted to the
    # global xperiod.  Take the mean from the FULL data filtered by that
    # predictor's window, excluding the treated unit.
    controls_all = data[data[unit] != trunit]
    for k, (col, win) in enumerate(zip(cols, windows)):
        vals = _clean(controls_all.loc[controls_all[time].isin(win), col]
                      .to_numpy(dtype=np.float64))
        finite = vals[np.isfinite(vals)]
        out[k] = float(finite.mean()) if finite.size else float("nan")
    return out


def _in_space_placebo(
    data: pd.DataFrame, synth_kw: dict, opts: dict, main: SynthResults,
    Y_treated: np.ndarray, Y_synthetic: np.ndarray, effect: np.ndarray,
    tidx: np.ndarray, pre: np.ndarray, post: np.ndarray, trperiod: float,
    mspe_pre: float, mspe_post: float, trunit: Any,
):
    """Re-run synth for every fake treated unit; build mspe + pointwise pval."""

    cutoff = opts["cutoff"]
    unit_col = synth_kw["unit"]
    time_col = synth_kw["time"]
    depvar = synth_kw["depvar"]

    # Treated row (synth2.ado:660).
    rows = [[mspe_pre, mspe_post, mspe_post / mspe_pre, 1.0]]
    cut_rows = [rows[0][:]]
    names: list[str] = [str(trunit)]
    removed: list[Any] = []
    # Effects matrix: treated first, then each selected fake unit's post effects
    # (synth2_placebo Mata :939-944).
    eff_cols = [effect[post]]

    for fake in opts["unit"]:
        kw = dict(synth_kw)
        kw["trunit"] = fake
        # NOTE: synth2.ado:253-256 does NOT forward customV to placebo runs.
        kw.pop("customV", None)
        try:
            r = synth(data, **kw)
        except Exception as exc:
            raise ConsistencyError(
                f"synth2: in-space placebo re-fit failed for fake unit "
                f"{fake!r}: {exc}"
            ) from exc
        eff = (r.Y_treated - r.Y_synthetic).ravel()
        fake_pre_mspe = float(r.RMSPE) ** 2
        fake_post_mspe = float(np.mean(eff[post] ** 2))
        ratio_pp = fake_post_mspe / fake_pre_mspe
        ratio_tc = fake_pre_mspe / mspe_pre
        row = [fake_pre_mspe, fake_post_mspe, ratio_pp, ratio_tc]
        rows.append(row)
        names.append(str(fake))
        keep = cutoff is None or ratio_tc <= cutoff
        if keep:
            cut_rows.append(row)
            eff_cols.append(eff[post])
        else:
            removed.append(fake)

    mspe = np.asarray(rows, dtype=float)
    mspe_cut = np.asarray(cut_rows, dtype=float)

    # Aggregate probability = mean(ratio_treated <= ratio_all), INCLUDING the
    # treated row (synth2.ado:441/443/448).
    prob = float(np.mean(mspe_cut[0, 2] <= mspe_cut[:, 2]))

    # Pointwise p-values (synth2.ado:947-949), >= comparison, INCLUDING the
    # treated effect itself in the denominator (:940).
    E = np.column_stack(eff_cols)       # T1 x (1 + n_selected)
    tr_eff = E[:, 0]
    two = np.mean(np.abs(tr_eff[:, None]) <= np.abs(E), axis=1)
    right = np.mean(tr_eff[:, None] <= E, axis=1)
    left = np.mean(tr_eff[:, None] >= E, axis=1)
    pval = np.column_stack([tr_eff, two, right, left])

    return mspe, pval, tuple(names), prob, tuple(removed)


def _leave_one_out(
    data: pd.DataFrame, synth_kw: dict, main: SynthResults,
    U_wt: np.ndarray, control_units: list[Any],
):
    """Re-run synth without each positive-weight donor; return min/max envelopes."""

    # Positive-weight donors, descending (synth2.ado:676-682).  U_wt carries
    # only weights, so recover the unit labels from W_weights by matching.
    W_labels = list(main.W_weights[:, 0])
    W_vals = np.asarray(main.W_weights[:, 1], dtype=float)
    donors = [
        (float(w), lab) for w, lab in zip(W_vals, W_labels) if w > 0
    ]
    donors.sort(key=lambda t: -t[0])

    all_donors = list(control_units)
    ys: list[np.ndarray] = []
    used: list[Any] = []
    for _, lab in donors:
        # Match the label back to the underlying unit code.
        code = None
        for u in all_donors:
            if str(u) == str(lab) or u == lab:
                code = u
                break
        if code is None:
            # unitnames may have replaced codes with labels; fall back to order.
            idx = len(used)
            code = all_donors[idx] if idx < len(all_donors) else lab
        remaining = [u for u in all_donors if u != code]
        kw = dict(synth_kw)
        kw["counit"] = remaining
        try:
            r = synth(data, **kw)
        except Exception as exc:
            raise ConsistencyError(
                f"synth2: leave-one-out re-fit failed excluding {code!r}: {exc}"
            ) from exc
        ys.append(r.Y_synthetic.ravel())
        used.append(code)

    if not ys:
        return None, None, None, None, 0, ()
    M = np.column_stack(ys)
    loo_min = M.min(axis=1).reshape(-1, 1)
    loo_max = M.max(axis=1).reshape(-1, 1)
    yt = main.Y_treated.ravel()
    eff = yt[:, None] - M
    return (
        loo_min, loo_max,
        eff.min(axis=1).reshape(-1, 1),
        eff.max(axis=1).reshape(-1, 1),
        len(ys), tuple(used),
    )
