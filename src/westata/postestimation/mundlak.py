"""``estat mundlak`` -- the Mundlak specification test after ``xtreg``.

``xtreg_postestimation.sthlp:366-370``:

    estat mundlak performs a Mundlak specification test, a test that nu is uncorrelated
    with the regressors in x.  estat mundlak is for use after xtreg with the re, cre, and
    fe options but not with the absorb() option or the vce(hc2) option.

The test is the one Mundlak (1978) proposed: add the WITHIN-GROUP MEANS of the regressors
to the random-effects equation.  Those means are what carries any correlation between the
unobserved effect ``nu`` and ``x``, so testing their coefficients jointly to zero is
exactly a test of that correlation.  A rejection means the random-effects estimator is
inconsistent and the fixed-effects one is preferred -- which is why it is a specification
test rather than a diagnostic.

The coefficient and its standard error come from re-estimating the augmented equation,
not from the original fit, so the test is not a rescaling of the Hausman statistic.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats


@dataclass
class MundlakResults:
    """The Mundlak specification test.

    Returned by :func:`estat_mundlak` (``xtreg_postestimation.sthlp``).

    Attributes
    ----------
    statistic : float
        Joint Wald statistic on the group-mean coefficients (``r(chi2)``).
        Enum source: n/a (``statistic`` is a continuous chi-square statistic,
        not a finite enumeration; no named constant).
    df : float
        Degrees of freedom, one per slope tested (``r(df)``).
    pvalue : float
        ``P > chi2(df)`` (``r(p)``).
    tested : list of str
        Names of the original slopes whose group means were tested.

    See Also
    --------
    estat_mundlak : Compute this result.

    Notes
    -----
    Corresponds to Stata's ``estat mundlak`` (``xtreg_postestimation.sthlp``,
    Mundlak 1978). The Wald statistic and rendered table follow the documented
    group-mean augmentation; see :func:`estat_mundlak` for the measured
    StataNow 19.5 values.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_mundlak(model)       # Stata: estat mundlak
        res.statistic, res.pvalue
    """

    statistic: float
    df: float
    pvalue: float
    tested: list[str]

    def __str__(self) -> str:
        names = ", ".join(self.tested)
        return (
            "\nMundlak specification test\n"
            f"H0: {names} jointly zero (nu uncorrelated with x)\n\n"
            f"  chi2({self.df:g}) = {self.statistic:9.4f}\n"
            f"  Prob > chi2 = {self.pvalue:9.4f}"
        )

    def to_dict(self) -> dict[str, float]:
        """Flatten to the ``r()`` names Stata returns for this test.

        ``xtreg_postestimation.sthlp`` documents ``r(chi2)``, ``r(df)`` and ``r(p)``.
        """

        return {
            "chi2": float(self.statistic),
            "df": float(self.df),
            "p": float(self.pvalue),
        }


def _require_panel(result: Any) -> tuple[Any, np.ndarray, list[str], str]:
    """The frame, the entity labels and the slope names of an ``xtreg`` fit.

    ``model_name`` is Stata's own spelling -- ``"xtreg, re"`` / ``"xtreg, fe"`` -- and
    ``panel_entity`` holds the GROUP LABELS as a coded array, not the name of a column.
    Both facts matter: keying off a column name put the entity vector nowhere and the
    first version refused every panel fit.
    """

    model_name = str(getattr(result, "model_name", "")).strip().lower()
    if not model_name.startswith("xtreg"):
        raise NotImplementedError(
            "estat mundlak is defined only after xtreg: Stata dispatches it through "
            "xtreg_estat.ado, which rejects non-panel results; got "
            f"{getattr(result, 'model_name', 'an unnamed model')!r}"
        )
    if "re" not in model_name and "cre" not in model_name and "fe" not in model_name:
        raise ValueError(
            "estat mundlak is for use after xtreg with the re, cre or fe options "
            f"(xtreg_postestimation.sthlp:369-370); this fit is {model_name!r}"
        )

    frame = getattr(result, "model_data", None)
    if frame is None:
        raise ValueError(
            "estat mundlak needs the estimation-sample data, which this result did not "
            "retain; refit with the formula interface"
        )

    entity_labels = getattr(result, "panel_entity", None)
    if entity_labels is None:
        raise ValueError(
            "estat mundlak needs the panel identifier; this result records no "
            "panel_entity"
        )
    labels = np.asarray(entity_labels)
    if labels.size != len(frame):
        raise ValueError(
            "estat mundlak: the panel identifier has "
            f"{labels.size} entries for {len(frame)} rows"
        )

    names = [
        str(name)
        for name in getattr(result, "param_names", [])
        if str(name) not in ("Intercept", "_cons", "const")
    ]
    return frame, labels, names, model_name


def _joint_wald(result: Any, terms: Sequence[str]) -> tuple[float, float, float]:
    """Wald statistic for ``terms`` jointly zero, from the fitted result."""

    names = list(result.param_names)
    positions = [names.index(term) for term in terms]
    params = np.asarray(result.params, dtype=float)[positions]
    covariance = np.asarray(result.cov_params(), dtype=float)
    block = covariance[np.ix_(positions, positions)]
    statistic = float(params @ np.linalg.solve(block, params))
    df = float(len(terms))
    return statistic, df, float(scipy_stats.chi2.sf(statistic, df))


def _quasi_demeaned_fit(
    frame: "pd.DataFrame",
    response: str,
    regressors: list[str],
    labels: Any,
    theta: float,
) -> Any:
    """Fit ``response`` on ``regressors`` after quasi-demeaning at a FIXED ``theta``.

    Returns a :class:`westata.results.base.StataResults`, so ``_joint_wald`` reads it the same way it reads a real
    estimator fit. The transform is Stata's: subtract ``theta`` times the group mean from every column INCLUDING the
    constant, which becomes ``1 - theta``.

    THE CONSTANT IS THE PART THAT IS EASY TO MISS. Dropping it made the two group-mean coefficients come out with the
    wrong sign (-.1935832 / .1986002 against Stata's .1844528 / -.3313774) while the first two still matched, so a
    check on the slopes alone would not have caught it.
    """

    from westata.results.base import StataResults

    values = frame.copy()
    transformed = {}
    for name in [response, *regressors]:
        column = pd.Series(np.asarray(values[name], dtype=float), index=values.index)
        transformed[name] = (column - theta * column.groupby(labels).transform("mean")).to_numpy()
    design = np.column_stack([transformed[name] for name in regressors])
    design = np.column_stack([design, np.full(len(values), 1.0 - theta)])
    names = list(regressors) + ["_cons"]
    target = transformed[response]
    coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    residual = target - design @ coefficients
    dof = max(len(values) - design.shape[1], 1)
    sigma2 = float(residual @ residual) / dof
    covariance = sigma2 * np.linalg.inv(design.T @ design)
    return StataResults(
        params=coefficients,
        param_names=names,
        cov=covariance,
        resid=residual,
        fittedvalues=design @ coefficients,
        nobs=len(values),
        df_resid=float(dof),
        df_model=float(design.shape[1] - 1),
        dist="z",
        model_name="xtreg_re_mundlak",
        cov_type="nonrobust",
        e={},
        design_matrix=(design, names),
    )


def estat_mundlak(
    result: Any,
    *,
    storer: Any = None,
    entity: str | None = None,
    time: str | None = None,
) -> MundlakResults:
    """Stata's ``estat mundlak``.

    Tests whether the individual effect ``nu`` is uncorrelated with the
    regressors by augmenting the random-effects equation with the within-group
    means of the slopes (Mundlak 1978). ``storer=`` supplies a callback for the
    augmented refit; ``entity=``/``time=`` are the panel identifiers needed to
    rebuild it via ``from_formula`` when no ``storer`` is given.

    Parameters
    ----------
    result : fitted panel result
        A fit from :class:`westata.RandomEffects` (or any panel estimator that recorded
        ``panel_entity``).
    storer : callable or None, optional
        Callback used to fit the augmented equation.  It receives the augmented frame
        and returns a fitted result.  Highest priority when given.
    entity : str or None, optional
        Name of the panel identifier column for the augmented refit.
    time : str or None, optional
        Name of the time column for the augmented refit.
        ``entity``/``time`` are required when ``storer`` is omitted, because the
        fit keeps coded group labels but not the column names that
        ``from_formula`` needs.

    Returns
    -------
    MundlakResults
        ``statistic``, ``df``, ``pvalue`` and ``tested`` (the slopes whose
        group means were tested). ``to_dict()`` gives ``r(chi2)``/``r(df)``/
        ``r(p)``.

    Raises
    ------
    NotImplementedError
        For a non-panel result.
    ValueError
        When the estimation data or panel identifier is unavailable, the model
        has no slopes, or ``entity``/``time`` are needed but missing.

    See Also
    --------
    estat_hettest : Heteroskedasticity test.

    Notes
    -----
    Mirrors Stata's ``estat mundlak`` (``xtreg_postestimation.sthlp:366-370``),
    which is for ``xtreg`` with ``re``/``cre``/``fe`` but not ``absorb()`` or
    ``vce(hc2)``. Stata holds the original variance components fixed: the
    augmented equation is fitted by quasi-demeaning at the stored ``theta``,
    reproducing its Wald statistic (1.610763 against its printed 1.61 on a
    measured 300-row, 30-group example).

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressRE.from_formula("y ~ x", data, entity="id").fit()
        res = estat_mundlak(model, entity="id")  # Stata: estat mundlak
        res.statistic
    """

    frame, labels, slopes, model_name = _require_panel(result)
    if not slopes:
        raise ValueError(
            "estat mundlak: the model has no regressors besides the constant, so there "
            "is no correlation between nu and x to test"
        )

    augmented = frame.copy()
    terms: list[str] = []
    for name in slopes:
        if name not in augmented.columns:
            raise ValueError(
                f"estat mundlak: {name!r} is not a column of the estimation data"
            )
        values = pd.Series(np.asarray(augmented[name], dtype=float), index=augmented.index)
        mean_name = f"__mundlak_{name}"
        # Group means over the CODED entity labels, which is what ``panel_entity``
        # carries -- there is no column to group by.
        augmented[mean_name] = values.groupby(labels).transform("mean").to_numpy()
        terms.append(mean_name)

    if storer is None:
        from westata.estimators.panel import PanelRegressRE

        if entity is None:
            raise ValueError(
                "estat mundlak: the fitted result keeps the coded group labels but not "
                "the panel COLUMN names, which the augmented refit needs.  Pass "
                "entity= (and time= if the original fit used it), or storer=."
            )
        response = str(getattr(result, "response_name", "") or "")
        if not response:
            raise ValueError(
                "estat mundlak: the result records no response name; pass storer="
            )
        # STATA HOLDS THE ORIGINAL VARIANCE COMPONENTS FIXED. MEASURED on StataNow 19.5 (300 rows, 30 groups x
        # 10 periods): the un-augmented `xtreg, re` stores rho = .17212784, and the AUGMENTED model reports the SAME
        # rho -- while a full refit here moved it to .17054994 and shifted the Wald statistic from 1.61 to 1.5168.
        #
        # So the augmented equation is fitted by QUASI-DEMEANING AT THE ORIGINAL theta (1 - sigma_e/sqrt(T
        # sigma_u^2 + sigma_e^2)), then plain OLS on the transformed data. Verified against all five of Stata's
        # augmented numbers -- coefficients .451902 / -.2442596 / .1844528 / -.3313774 / .8910008, standard errors
        # .0611279 / .0645283 / .3653393 / .2778907 / .1035656, and chi2 1.610763 against its printed 1.61.
        theta = float((getattr(result, "e", None) or {}).get("theta", float("nan")))
        if not np.isfinite(theta):
            formula = f"{response} ~ " + " + ".join(list(slopes) + terms)
            refit = PanelRegressRE.from_formula(
                formula, augmented, entity=entity, time=time
            ).fit()
        else:
            refit = _quasi_demeaned_fit(
                augmented, response, list(slopes) + terms, labels, theta
            )
    else:
        refit = storer(augmented)

    statistic, df, pvalue = _joint_wald(refit, terms)
    return MundlakResults(
        statistic=statistic, df=df, pvalue=pvalue, tested=list(slopes)
    )
