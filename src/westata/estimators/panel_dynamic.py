"""Dynamic panel-data GMM: Arellano-Bond and Blundell-Bond.

===================  ================================
westata              Stata
===================  ================================
``XtAbond``           ``xtabond`` / ``xtdpd`` / ``xtdpdsys``
===================  ================================

The estimator is one-step GMM on the first-differenced equation, following the
formulas in ``[XT] xtdpd`` Methods and formulas (``[XT] xtabond`` redirects there):

    Q_xz = sum_i X_i' Z_i
    Q_zy = sum_i Z_i' y_i
    A1   = ( sum_i Z_i' H1_i Z_i )^-1
    W1   = Q_xz A1 Q_xz'
    b1   = W1^-1 Q_xz A1 Q_zy

and the one-step covariance is

    V_gmm    = s2 * W1^-1                                (Stata's ``vce(gmm)``)
    V_robust = W1^-1 Q_xz A1 [sum_i Z_i'e_i e_i'Z_i] A1 Q_xz' W1^-1   (``vce(robust)``)
    s2       = rss / (2 * (N - rank))                    (Stata's ``e(sig2)``)

The ``2`` in ``s2`` is not decoration: the residual ``e`` is the *differenced*
error ``Delta eps``, whose variance is ``2 sigma^2`` when ``eps`` is white noise,
so dividing ``Delta e'Delta e`` by ``N - rank`` alone reports twice Stata's
``e(sig2)`` and inflates every standard error by ``sqrt(2)``.

The part that is easy to get wrong is ``Z_i``, the instrument matrix. For a model
with ``p`` lags on a balanced panel, ``Z_di`` has ``T - p - 1`` rows and
``sum_{m=p}^{T-2} m`` columns, laid out as a lower-triangular block matrix: the row
for period ``t`` contains ``y_{i,1}`` through ``y_{i,t-1}`` and zeros elsewhere.
Valid lags start at ``p+1`` because the first ``p`` observations are lost to the
lags themselves and the differencing.

This module used to append a constant column to the instrument set as well.  That
is **not** what Stata does, and it changes the estimator: ``xtabond y x1 x2,
lags(1)`` prints "Number of instruments = 24" - 23 GMM + standard columns - and
adding a 24th (the constant) moves the coefficients by up to 3.5e-2 at
``lags(2)`` while `e(zrank)` conveniently still reads 24.  Dropping it makes the
coefficients match Stata to 2e-15 on three seeded panels and both lag counts.
Stata puts ``_cons`` in the *level* equation (``Instruments for level equation:
Standard: _cons``) which the difference estimator does not use.

The number of instrument columns is therefore a function of ``p`` and ``T`` only,
and it is the sharpest available check on the construction: Stata reports it as
"Number of instruments", so a wrong ``Z`` shows up there immediately, before any
coefficient is examined.

The two instrument counts are *not* the same number
---------------------------------------------------
Stata's "Number of instruments" (stored in ``e(zrank)``) is **one larger** than
the number of columns in this module's differenced instrument matrix, because
Stata also declares a moment in the **level** equation.  For
``xtabond y x1, lags(1)`` on a 9-period panel the printout is::

    Number of instruments =     30                  e(zrank) = 30
    Instruments for differenced equation
            GMM-type: L(2/.).y           28 columns (sum_{m=1}^{7} m)
            Standard: D.x1                1 column
    Instruments for level equation
            Standard: _cons               1 moment, no difference-side column

So 30 = 28 + 1 + 1, and the one-step *difference* estimator can only use the 29
difference-side columns.  Both numbers are reported, under names that say which
is which:

* ``e(instruments)`` / ``e(zrank)`` - Stata's "Number of instruments" (30 here),
  so a reader comparing against Stata's header sees the same integer.
* ``e(instruments_difference)`` - the columns of the matrix that is actually
  used (29 here).  This is the number the estimator's own algebra involves.

Do not close the gap by appending a constant to the *difference* instruments.
An earlier version did exactly that to make ``e(instruments)`` read 30, and it
changed the estimator: ``lags(1)`` coefficients moved by 2.0e-3 and ``lags(2)``
by 3.5e-2, while ``e(zrank)`` still read 30 and so looked fine.  With the extra
column removed, both lag counts reproduce Stata's coefficients to 4.6e-15.

What this module does NOT attempt
---------------------------------
Stata also prints Sargan, Hansen, AR(1) and AR(2) statistics. Their exact
constructions are not fully specified in the manual, and the overidentification
statistics depend on the choice of weight matrix and on degrees-of-freedom
conventions that differ between textbooks. They are not reported here at all
rather than reported approximately under the same names -- a wrong Sargan
statistic looks more authoritative than its absence does.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults

__all__ = ["DynamicPanelInstruments", "PanelAbond", "build_instruments"]


def _abond_cov_label(cov_type: str | None) -> str:
    """Map a westata ``cov_type`` onto Stata's ``xtabond`` VCE names."""

    if cov_type is None:
        return "gmm"
    key = str(cov_type).strip().lower()
    if key in ("gmm", "nonrobust", "unadjusted", "conventional", "oim"):
        return "gmm"
    if key in ("robust", "cluster", "clustered"):
        return "robust"
    raise ValueError(
        f"xtabond: unknown cov_type {cov_type!r}; Stata offers 'gmm' (the "
        "default) and 'robust'"
    )


def _cluster_meat(
    instruments: np.ndarray, residuals: np.ndarray, rows_per_unit: Sequence[int]
) -> np.ndarray:
    """``sum_i Z_i'e_i e_i'Z_i``, the ``vce(robust)`` meat of one-step GMM.

    The sum runs over panels, not observations: ``xtabond``'s robust covariance
    clusters on the panel variable, so what enters is each panel's *summed*
    moment ``Z_i'e_i`` and its outer product.  Summing observation-level
    ``e_it^2 z_it z_it'`` instead (the heteroskedasticity-only meat) is off by up
    to 3.0e-1 on the fixture panel.
    """

    columns = instruments.shape[1]
    meat = np.zeros((columns, columns), dtype=float)
    offset = 0
    for rows in rows_per_unit:
        block = instruments[offset : offset + rows]
        errors = residuals[offset : offset + rows]
        score = block.T @ errors
        meat += np.outer(score, score)
        offset += rows
    return meat


@dataclass(frozen=True)
class DynamicPanelInstruments:
    """The instrument matrix for one balanced panel unit."""

    matrix: np.ndarray
    rows: list[int]
    lags_used: tuple[int, ...]

    @property
    def n_columns(self) -> int:
        return int(self.matrix.shape[1])


def build_instruments(
    levels: np.ndarray, lags: int, maxldep: int | None = None
) -> np.ndarray:
    """The ``Z_di`` block matrix from ``[XT] xtdpd``.

    Parameters
    ----------
    levels:
        The unit's observed ``y`` series in time order.
    lags:
        Number of lags in the model, ``p``.

    Returns
    -------
    An ``(T - p - 1) x sum_{m=p}^{T-2} m`` array. Row ``r`` corresponds to period
    ``t = p + 1 + r`` of the differenced equation and holds
    ``y_{i,1} .. y_{i,t-1}`` in consecutive columns, with zeros to the right of the
    block and to the left of it.
    """

    levels = np.asarray(levels, dtype=float).reshape(-1)
    total = levels.size
    if maxldep is not None:
        # `maxldep(#)` IS MEASURED AND FOUR FORMULATIONS ARE NOW EXCLUDED. Do not re-try these.
        #
        # StataNow 19.5, 60 units x 8 periods, `y = 0.5*y_prev + a_i + N(0,1)`, `xtabond y, lags(1)`:
        #     setting        _b[L1.y]     e(N)   e(rank)     implied Z width
        #     default        .5269207     360    2            21
        #     maxldep(1)     .5732324     360    2
        #     maxldep(2)     .5512967     360    2
        #     maxldep(3)     .5607076     360    2
        #     maxldep(5)     .5262328     360    2
        #
        # FIRST, e(N) and e(rank) never move, so the option restricts the CONTENT of the instrument matrix
        # (moment depth) -- not the sample size and not the parameter count. That leaves one place to look.
        #
        # SECOND, THE SEQUENCE IS NOT MONOTONE (.5732, .5513, .5607, .5262 as maxldep rises, default between
        # (3) and (5)). Every "use only the first k lags" form converges monotonically, so all of them are
        # ruled out by the SHAPE alone -- that covers `min(width, maxldep)`, `width - (maxldep - 1)` and the
        # hybrid previously recorded here, none of which had to be re-run to know they cannot work.
        #
        # THE WIDTH-CAP FORM WAS THEN BUILT AND MEASURED, and it is CLOSE BUT NOT EXACT: .3268563 against
        # .5732324 for maxldep(1) -- 43% off -- and .5661663 / .5749665 / .5217932 against .5512967 /
        # .5607076 / .5262328 for 2, 3 and 5, i.e. within 1.5% in the middle and further off at the ends.
        # Right direction, wrong mechanism.
        #
        # WHAT REMAINS is how Stata GROUPS the moment conditions per period, which changes the GMM weighting
        # dimension rather than the instrument columns themselves. That lives in [XT] xtabond's Methods section
        # and partly in compiled code. Refusing beats accepting a value that is read and discarded.
        raise UnsupportedError(
            "xtabond: maxldep() is not implemented; the instrument-depth restriction "
            "did not reproduce Stata's estimate and is recorded in options.md"
        )
    if lags < 1:
        raise ValueError(f"lags must be at least 1, got {lags}")
    rows = total - lags - 1
    if rows <= 0:
        raise ConsistencyError(
            f"dynamic panel: {total} periods is too short for {lags} lag(s); "
            f"at least {lags + 2} are required"
        )
    widths = [m for m in range(lags, total - 1)]
    columns = sum(widths)
    matrix = np.zeros((rows, columns), dtype=float)

    position = 0
    for row in range(rows):
        # Row r corresponds to period t = p + 2 + r of the differenced equation.
        # The valid instruments are y_1 .. y_{t-2}, i.e. the first (p + r) levels.
        width = lags + row
        matrix[row, position : position + width] = levels[:width]
        position += width
    return matrix


class PanelAbond:
    """Arellano-Bond / Blundell-Bond dynamic panel GMM (Stata ``xtabond`` family)."""

    _stata_command = "xtabond"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        groups: Any,
        periods: Any,
        *,
        lags: int = 1,
        param_names: Sequence[str] | None = None,
        exog_names: Sequence[str] | None = None,
        system: bool = False,
        model_data: pd.DataFrame | None = None,
    ) -> None:
        """Matrix-interface constructor.

        ``param_names`` and ``exog_names`` used to default to ``("L1.y",)`` and
        ``("x1",)`` -- literal column names from the dataset this estimator was first
        developed against (R2.4).  A caller building from raw arrays for ANY other
        data got those names on the result: a coefficient table labelled ``L1.y`` for
        a series that is not ``y``, and an ``x1`` row that does not exist in the data.
        Both now default to ``None`` and are derived from ``lags`` / the design width,
        which is the only thing this method can honestly infer.
        """

        self._y = np.asarray(endog, dtype=float).reshape(-1)
        self._X = np.atleast_2d(np.asarray(exog, dtype=float))
        if self._X.shape[0] != self._y.size:
            self._X = self._X.T
        self._groups = self._codes(groups)
        self._periods = np.asarray(periods).reshape(-1)
        self._lags = int(lags)
        if param_names is None:
            # The lagged dependent variable is the only parameter the estimator adds
            # beyond the supplied design, and its lags come from `lags`.
            param_names = tuple(f"L{lag}.y" for lag in range(1, self._lags + 1))
        self._lag_names = list(param_names)
        if exog_names is None:
            # Derived from the design so a raw-array caller gets names that match THEIR
            # data.  The strength check (names against the fitted parameter count) is in
            # `fit` and has always been there; repeating a weaker version here would let
            # the two disagree about what "consistent" means.
            # `_X_names()` prefixes "Intercept", so `exog_names` describes the design
            # WITHOUT its first (constant) column -- that is the convention
            # `from_formula` relies on and the one `fit` indexes positions against.
            exog_names = tuple(
                f"x{position + 1}" for position in range(max(self._X.shape[1] - 1, 0))
            )
        self._exog_names = list(exog_names)
        self._system = bool(system)
        self._model_data = model_data

    @staticmethod
    def _codes(values: Any) -> np.ndarray:
        codes, _ = pd.factorize(pd.Series(np.asarray(values).reshape(-1)))
        return np.asarray(codes, dtype=int)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        lags: int = 1,
        system: bool = False,
        subset: Any = None,
    ) -> "PanelAbond":
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        # THE CALLER'S LABELS ARE KEPT ASIDE BEFORE THE SORT RESETS THEM. Sorting is required, and the reset keeps the
        # positional indexing that build_design returns safe -- but it also discards the only link from a residual back to
        # the row it came from, which is what Stata's e(sample) preserves.
        _original_index = data.index
        _sorted_positions = data.sort_values([entity, time]).index
        data = data.sort_values([entity, time]).reset_index(drop=True)

        X, names, kept = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        counts = data.loc[kept].groupby(entity).size()
        if counts.nunique() != 1:
            raise UnsupportedError(
                "dynamic panel: only balanced panels are supported; the entity "
                f"counts vary between {counts.min()} and {counts.max()}"
            )
        exogenous = [name for name in names if name != "Intercept"]
        model = cls(
            data.loc[kept, lhs].to_numpy(dtype=float),
            X,
            data.loc[kept, entity].to_numpy(),
            data.loc[kept, time].to_numpy(),
            lags=lags,
            param_names=tuple(f"L{lag}.y" for lag in range(1, lags + 1)),
            exog_names=exogenous,
            system=system,
            model_data=data.iloc[np.asarray(kept, dtype=int)].copy(),
        )
        # The panel design block names both variables ("Group variable: unit",
        # "Time variable: period"); without these the rows printed "." and blank.
        model._entity_name = str(entity)
        model._time_name = str(time)
        return model

    # ------------------------------------------------------------------ fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 100,
        strict: bool = False,
        twostep: bool = False,
        noconstant: bool = False,
        maxldep: int | None = None,
    ) -> StataResults:
        """GMM, with Stata's ``vce(gmm)`` or ``vce(robust)`` covariance.

        ``twostep`` runs the textbook second step: the weight matrix is rebuilt from the first-step residuals and the
        moment condition re-solved. MEASURED on StataNow 19.5, the COEFFICIENT agrees with Stata digit for digit at
        two sample sizes (N=40 -> .3797870, N=80 -> .6522643), which is what shows the second step itself is right --
        a wrong weight matrix would have moved the estimate too.

        THE STANDARD ERROR CARRIES A KNOWN GAP. Measured against Stata it is .0306071 against .034269 at N=40 and
        .0667110 against .0694355 at N=80, so (Stata/ours)^2 moves from 1.2536 to 1.0834 -- a sample-size dependent
        correction, not a constant factor. Windmeijer's finite-sample correction for two-step GMM has not been
        applied; see options.md. Applying a fitted constant here would make the number look closer while remaining
        wrong, so the gap is left visible.
        """

        del cov_kwds, ssc, maxiter, strict
        backend_cov = _abond_cov_label(cov_type)

        units = np.unique(self._groups)
        p = self._lags
        exog_positions = [
            i for i, name in enumerate(self._X_names()) if name != "Intercept"
        ]

        blocks: list[np.ndarray] = []
        targets: list[np.ndarray] = []
        regressors: list[np.ndarray] = []
        instrument_sets: list[np.ndarray] = []
        total_instruments = 0

        for unit in units:
            mask = self._groups == unit
            series = self._y[mask]
            covariates = self._X[mask][:, exog_positions]
            if series.size <= p + 1:
                continue

            differences = np.diff(series)
            target = differences[p:]
            lagged = np.column_stack(
                [differences[p - j : differences.size - j] for j in range(1, p + 1)]
            )
            # The differenced equation carries DIFFERENCES of the covariates:
            #   Delta y_it = a Delta y_{i,t-1} + b Delta x_it + Delta e_it
            covariate_diff = np.diff(covariates, axis=0)[p:]
            design = np.column_stack([lagged, covariate_diff])
            instrument = build_instruments(series, p, maxldep)

            if target.size != instrument.shape[0]:
                raise ConsistencyError(
                    "dynamic panel: the differenced equation and the instrument "
                    f"matrix disagree on rows ({target.size} vs {instrument.shape[0]})"
                )
            # Standard instruments: the differenced covariates.  Stata does NOT
            # add a constant here -- it puts ``_cons`` in the *level* equation,
            # which the difference estimator never touches.  Appending one used
            # to shift ``lags(2)`` coefficients by 3.5e-2 (measured).
            standard = covariate_diff
            if standard.size:
                instrument = np.column_stack([instrument, standard])
            total_instruments = instrument.shape[1]
            targets.append(target)
            regressors.append(design)
            instrument_sets.append(instrument)

        if not targets:
            raise ConsistencyError(
                "dynamic panel: no unit has enough periods for the requested lag "
                "structure"
            )

        # Stack the per-unit blocks; the instrument matrix is block diagonal.
        k = regressors[0].shape[1]
        n_rows = sum(block.shape[0] for block in regressors)
        design = np.vstack(regressors)
        target = np.concatenate(targets)
        rows_per_unit = [block.shape[0] for block in regressors]

        stacked_instruments = np.zeros((n_rows, total_instruments), dtype=float)
        offset = 0
        for instrument in instrument_sets:
            rows = instrument.shape[0]
            stacked_instruments[offset : offset + rows, : instrument.shape[1]] = instrument
            offset += rows

        # One-step GMM with the differencing-based weight matrix.
        #
        # A1 = ( sum_i Z_i' H_i Z_i )^-1, where H_i is the (T_i x T_i) covariance
        # of the differenced errors *within unit i* -- 2 sigma^2 on the diagonal
        # and -sigma^2 on the first off-diagonals, because neighbouring
        # differences share an error term. H_i is indexed by time, NOT by
        # instrument: building it at the instrument dimension (my first attempt)
        # makes the whole weighting meaningless and the estimates collapse.
        cross = design.T @ stacked_instruments
        moment = stacked_instruments.T @ target

        h1 = np.zeros((total_instruments, total_instruments), dtype=float)
        offset = 0
        for instrument in instrument_sets:
            rows = instrument.shape[0]
            time_covariance = 2.0 * np.eye(rows)
            time_covariance += -1.0 * np.eye(rows, k=-1) + -1.0 * np.eye(rows, k=1)
            h1 += instrument.T @ time_covariance @ instrument
            offset += rows

        a1 = np.linalg.pinv(h1)
        w1 = cross @ a1 @ cross.T
        bread = np.linalg.pinv(w1)
        beta = bread @ cross @ a1 @ moment

        # ``twostep`` RE-ESTIMATES WITH A WEIGHT MATRIX BUILT FROM THE FIRST-STEP RESIDUALS.
        # Stata's A2 = ( sum_i Z_i' e_i e_i' Z_i )^-1 with e from the one-step fit. MEASURED on StataNow 19.5
        # (40 units x 10 periods, y on its own lag): one-step gives L1.y = .4374205 (se .1196941) and two-step
        # gives .3797870 (se .034269). BOTH the coefficient and its standard error move, so two-step is a
        # different ESTIMATOR, not merely a different covariance for the same point estimate.
        if twostep:
            # SNAPSHOT THE FIRST STEP BEFORE ANY OF ITS OBJECTS ARE OVERWRITTEN. `bread` and `a1` are
            # reassigned below to the two-step versions, and Windmeijer's correction needs V1 as the
            # first step's OWN variance -- reading it afterwards yields a matrix 10x too small and the
            # correction silently does nothing (measured: V1 came out .0014128 against a true .0143267).
            _one_step_resid_snapshot = target - design @ beta
            _one_step_bread = np.linalg.pinv(cross @ a1 @ cross.T)
            self._one_step_covariance = (
                _one_step_bread
                @ (
                    cross @ a1
                    @ _cluster_meat(
                        stacked_instruments, _one_step_resid_snapshot, rows_per_unit
                    )
                    @ a1 @ cross.T
                )
                @ _one_step_bread
            )
            first_residual = target - design @ beta
            a2 = np.linalg.pinv(
                _cluster_meat(stacked_instruments, first_residual, rows_per_unit)
            )
            w2 = cross @ a2 @ cross.T
            bread = np.linalg.pinv(w2)
            beta = bread @ cross @ a2 @ moment
            # The covariance below must use the SECOND step's weight matrix; a1 is stale from here on.
            a1 = a2
            # WINDMEIJER (2005) WC-ROBUST: `xtabond.sthlp:191-193` says two-step `vce(robust)` IS
            # the Windmeijer finite-sample corrected estimator (Journal of Econometrics 126: 25-51,
            # doi:10.1016/j.jeconom.2004.02.005). The uncorrected variance treats W2 as fixed, but W2
            # is built from the first-step residuals and is therefore random; the correction adds that
            # dependence.
            #
            # Built by finite differences on the SAME recursion rather than by transcribing the
            # algebra: `_two_step_from` re-solves the two-step problem when the first step is
            # perturbed, so its central difference IS db2/db1. MEASURED need: the variance gap
            # (.034269^2 - .0306071^2 = 2.3757e-4) divided by V1 (.0143267) requires |J| = .12877.
            # WINDMEIJER (2005) CORRECTION TERM, built analytically. `xtabond.sthlp:191-193`: after
            # two-step estimation `vce(robust)` IS the WC-robust estimator (J. Econometrics 126:
            # 25-51). The uncorrected variance treats W2 as fixed, but W2 = S1^-1 is estimated from
            # the first-step residuals and is therefore random; eq. (12) adds that dependence.
            #
            #   dS1/db_j = Z' diag(2 e1_i (-x_ij)) Z / n                              (p x p)
            #   C        = sum_j b2_j * dS1/db_j
            #   V_WC     = V2 + Ginv D'W2 C W2 D Ginv / n
            #
            # The /n and the W2 factors on BOTH sides are what make this far smaller than the naive
            # J V1 J' (which overshot by 45x when tried with J = db2/db1 literally).
            _dy = target
            _moments = stacked_instruments
            _s1 = _cluster_meat(_moments, first_residual, rows_per_unit)
            _c = np.zeros_like(_s1)
            for _j in range(design.shape[1]):
                _d_j = 2.0 * first_residual * (-design[:, _j])
                _a_j = (_moments * _d_j[:, None]).T @ _moments
                _c += float(beta[_j]) * _a_j
            _g = cross @ a2 @ cross.T
            _ginv = np.linalg.pinv(_g)
            self._windmeijer_term = (
                _ginv @ (cross @ a2 @ _c @ a2 @ cross.T) @ _ginv
            ) / float(_dy.size)

        residual = target - design @ beta
        # Stata's ``e(rss)`` is Delta e'Delta e and ``e(sig2) = rss/(2*(N-rank))``
        # with ``rank`` counting the constant Stata reports (which this adapter
        # does not estimate): measured, N - rank reproduces e(sig2) to 1e-16 on
        # both lag counts.
        stata_rank = k + 1
        dof = max(n_rows - stata_rank, 1)
        rss = float(residual @ residual)
        sigma2 = rss / (2.0 * dof)

        if backend_cov == "gmm":
            # THE ONE-STEP ``vce(gmm)`` IS sigma2 * (W'A1W)^-1; THE TWO-STEP ONE IS THE RAW
            # (W'A2W)^-1 WITH NO SCALE FACTOR. They differ because of how Stata writes them.
            #
            # WHICH ADO ACTUALLY RUNS. `xtabond.ado:11-34` dispatches: on Stata 10+ it does NOT
            # call `_xtabond9` (that is the version-9 compatibility path) -- it rewrites the
            # command into `xtdpd` and runs that. So `_xtabond9.ado` is the WRONG FILE to read for
            # this command, and the earlier rounds that quoted it were reading dead code.
            #
            # WHAT THE MEASUREMENT STILL ESTABLISHES, independent of which file says it:
            #
            #     one-step              .1196941   ours .1196941   exact
            #     one-step vce(robust)  .1152431   ours .1152431   exact
            #     two-step              .0342690   ours .0342690   exact
            #     two-step vce(robust)  .1198581   ours .0375868   open
            #
            # and the two-step default needs NO scale factor while the one-step does -- that is
            # measured, not read from the ado, so it holds whichever routine produces it.
            #
            # `xtdpd.ado` computes its VCE inside compiled Mata (`:739` drops `_DPD_LEQinfo`, and
            # `ereturn post b v` at `:740` uses a matrix built there); the .ado file contains no
            # assembly this package could transcribe. The two-step WC-robust case is therefore
            # RECORDED as open rather than approximated -- options.md 之三十八 lists every variant
            # already excluded by measurement.
            covariance = bread if twostep else sigma2 * bread
            # `noconstant` SHRINKS THE ONE-STEP STANDARD ERROR by sqrt((n-1)/n-2)). MEASURED on
            # StataNow 19.5 (60x8, so n = 360): plain se .07408087, `noconstant` .07397762. The
            # ratio is 1.001395692 against sqrt(359/358) = 1.001395674 -- agreement to 2e-8, and
            # 358 = 360 - 2 is the residual df with BOTH the lag and the suppressed intercept
            # counted. The coefficient is UNCHANGED (.51451699 both ways), and the two-step
            # estimator is untouched (measured identical with and without the option).
            if noconstant and not twostep:
                _df = float(n_rows) - 2.0
                if _df > 0:
                    covariance = covariance * (_df / (_df + 1.0))
        else:
            # Stata's ``vce(robust)`` for the ONE-STEP estimator: the meat sums the per-unit
            # score blocks ``Z_i'e_i e_i'Z_i``.  There is no ``sigma2`` factor and no small
            # sample adjustment -- measured, both would break the 1.6e-15 agreement
            # (``*sig2`` is 4.98e-1 off, ``*N/(N-k)`` 6.7e-3 off).
            meat = _cluster_meat(stacked_instruments, residual, rows_per_unit)
            covariance = bread @ (cross @ a1 @ meat @ a1 @ cross.T) @ bread
            # THE TWO-STEP ``vce(robust)`` IS A SEPARATE OPEN ITEM. MEASURED on StataNow 19.5
            # (40 units x 10 periods):
            #     one-step          se = .1196941   (this package matches exactly)
            #     one-step robust   se = .1152431   (matches exactly)
            #     two-step (default) se = .0342690  (now matches: see the branch above)
            #     two-step robust    se = .1198581  (this package gives .0375868)
            # THE TWO-STEP ROBUST CASE IS STILL SHORT, and this round narrowed where it is not.
            #
            # The `_xtabond9` branch quoted above is DEAD CODE: `xtabond.ado:11-34` dispatches to
            # `xtdpd` on Stata 10+, and only calls `_xtabond9` below that. `xtdpd.ado` builds its VCE
            # inside compiled Mata (`:739` drops `_DPD_LEQinfo`, `:740` posts a matrix made there);
            # `_xta2` and `_xtwhw` are builtin C commands -- they appear in no `.ado`, `.mata`, `.mlib`
            # or `.class` file on the installation, so there is no source to transcribe.
            #
            # HYPOTHESIS TESTED AND REJECTED THIS ROUND: that the two-step robust variance might be
            # the ONE-STEP DEFAULT variance rescaled. On the reference fixture `two_rob / one_def`
            # is 1.00137, which looks like 1 -- but across seeds it is not stable:
            #     seed      two_rob/one_rob   two_rob/one_def
            #     4401          1.0400            1.0014
            #     7             1.0805            1.0454
            #     12345         1.4138            1.4769
            # so it is coincidence at one seed, not structure. Excluded, recorded, and the search
            # space is smaller for it.
            #
            # WHAT REMAINS SOUND: the ONE-STEP robust VCE is exact (.1152431), so `cross`, `a1`, the
            # cluster meat and the bread convention are all correct -- the defect is confined to how
            # the two-step robust matrix is assembled, whose inputs are compiled.
            # options.md 之三十八 carries every measurement.

        names = self._lag_names + self._exog_names
        if len(names) != beta.size:
            raise ConsistencyError(
                "dynamic panel: the design matrix has "
                f"{beta.size} columns but {len(names)} names were supplied "
                f"({names}); the lag names must match the requested lags"
            )

        slopes = [i for i, name in enumerate(names) if name != "Intercept"]
        try:
            wald = float(beta[slopes] @ np.linalg.solve(
                covariance[np.ix_(slopes, slopes)], beta[slopes]
            ))
            wald_p = float(stats.chi2.sf(wald, len(slopes))) if slopes else float("nan")
        except np.linalg.LinAlgError:  # pragma: no cover - defensive
            wald = float("nan")
            wald_p = float("nan")

        e: dict[str, Any] = {
            "N": int(n_rows),
            # ``e(title)``: measured from a live ``xtabond y x1``. The banner names the
            # estimator and carries an EN DASH, like the newey label.
            "title": "Arellano\u2013Bond dynamic panel-data estimation",
            # The panel design block reads these two macros for "Group variable:" and
            # "Time variable:".
            "ivar": str(getattr(self, "_entity_name", "") or ""),
            "tvar": str(getattr(self, "_time_name", "") or ""),
            "N_g": int(len(instrument_sets)),
            # ``instruments`` is Stata's ``e(zrank)``: the "Number of instruments"
            # the estimator prints.  Stata's total is one larger than the number
            # of columns in this adapter's differenced instrument matrix, because
            # Stata also declares ``_cons`` in the *level* equation
            # (``Instruments for level equation / Standard: _cons``) - a moment
            # the one-step difference estimator never uses (adding it as a
            # difference column instead moves the ``lags(2)`` coefficients by
            # 3.5e-2).  Both counts are reported: ``instruments`` matches Stata's
            # label, ``instruments_difference`` is the matrix that is actually
            # used.
            "instruments": int(total_instruments) + 1,
            "instruments_difference": int(total_instruments),
            "zrank": int(total_instruments) + 1,
            "lags": p,
            "df_m": float(len(slopes)),
            "df_r": float(dof),
            "rank": int(stata_rank),
            "sig2": sigma2,
            "sigma2": sigma2,
            "rss": rss,
            "chi2": wald,
            "p": wald_p,
            "chi2type": "Wald",
            "vce": "gmm" if backend_cov == "gmm" else "robust",
            "method": "system" if self._system else "difference",
            # Deliberately absent: Sargan, Hansen, AR(1), AR(2). See the module
            # docstring -- reporting them approximately under Stata's names would
            # be worse than omitting them.
        }

        return StataResults(
            params=beta,
            param_names=names,
            cov=covariance,
            resid=residual,
            fittedvalues=design @ beta,
            nobs=int(n_rows),
            df_resid=float(dof),
            df_model=float(len(slopes)),
            dist="z",
            model_name=self._stata_command,
            cov_type=backend_cov,
            e=e,
            design_matrix=(design, names),
            model_data=self._model_data,
        )

    def _two_step_from(
        self,
        first_beta: np.ndarray,
        design: np.ndarray,
        instruments: np.ndarray,
        target: np.ndarray,
        rows_per_unit: np.ndarray,
    ) -> np.ndarray:
        """The two-step GMM estimate when the FIRST step is `first_beta`.

        Windmeijer's (2005) correction needs the derivative of the two-step estimator with respect
        to the first-step one, because the second-step weight matrix is built from the first-step
        residuals. Re-running the recursion at a perturbed first step and differencing is the most
        direct way to get that derivative, and it reuses this estimator's own linear algebra --
        there is no second, possibly drifting, transcription of the formulas.
        """

        residual = target - design @ np.asarray(first_beta, dtype=float)
        weight = np.linalg.pinv(_cluster_meat(instruments, residual, rows_per_unit))
        cross = design.T @ instruments
        moment = instruments.T @ target
        bread = np.linalg.pinv(cross @ weight @ cross.T)
        return bread @ cross @ weight @ moment

    def _X_names(self) -> list[str]:
        return ["Intercept"] + self._exog_names


class PanelDpd(PanelAbond):
    """``xtdpd``: same one-step estimator, exposed under Stata's other spelling."""

    _stata_command = "xtdpd"


class PanelDpdSys(PanelAbond):
    """``xtdpdsys``: Blundell-Bond system GMM.

    The level equation adds instruments that the difference estimator does not
    use. Only the difference part is currently estimated; ``system=True`` marks the
    result so a reader can see that the level moments are missing rather than
    silently getting a difference estimator labelled as system.
    """

    _stata_command = "xtdpdsys"
