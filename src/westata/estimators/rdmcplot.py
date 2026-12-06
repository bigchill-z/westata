"""rdmcplot is the plotting companion of rdmc: it draws the binned means per cutoff.

Its arithmetic is rdplot applied to each cutoff's subsample, so it is implemented by looping rdplot --
which is already exact (all eight binselect rules match Stata). No new estimation code is needed, and
inventing one would risk disagreeing with rdplot.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from westata.estimators.rdplot import rdplot


class RDMCPlotResults:
    """Outcome of ``rdmcplot``: one binned-plot payload per cutoff."""

    def __init__(
        self,
        *,
        cutoffs: list[float],
        plots: list,
        order: int,
        binselect: str,
    ) -> None:
        self.cutoffs = cutoffs
        self.plots = plots
        self.order = order
        self.binselect = binselect

    def to_dict(self) -> dict:
        """The per-cutoff bin counts and binned means."""

        return {
            "cutoffs": list(self.cutoffs),
            "order": self.order,
            "binselect": self.binselect,
            "plots": [plot.to_dict() for plot in self.plots],
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per bin, tagged by cutoff and side."""

        frames = []
        for cutoff, plot in zip(self.cutoffs, self.plots):
            frame = plot.to_frame()
            frame.insert(0, "cutoff", cutoff)
            frames.append(frame)
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    def __str__(self) -> str:
        lines = ["", "RD plots with multiple cutoffs", ""]
        for cutoff, plot in zip(self.cutoffs, self.plots):
            lines.append(
                f"cutoff {cutoff:>8.3f}: bins {plot.bins_left}/{plot.bins_right}"
            )
        return "\n".join(lines)


def rdmcplot(
    response,
    running,
    cutoff_variable,
    *,
    order: int = 1,
    binselect: str = "esmv",
    bins: int | None = None,
) -> RDMCPlotResults:
    """Stata's ``rdmcplot``: the binned-plot data for each cutoff in a multi-cutoff design."""

    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]

    cvar = np.asarray(cutoff_variable, dtype=float).reshape(-1)
    if cvar.size == y.size:
        per_observation = cvar
        cutoff_list = [float(value) for value in np.unique(cvar)]
    else:
        cutoff_list = [float(value) for value in np.atleast_1d(cutoff_variable)]
        nearest = np.argmin(
            np.abs(x[:, None] - np.asarray(cutoff_list)[None, :]), axis=1
        )
        per_observation = np.asarray(cutoff_list)[nearest]

    plots = []
    for cutoff in cutoff_list:
        subset = per_observation == cutoff
        plots.append(
            rdplot(
                y[subset],
                x[subset],
                cutoff=cutoff,
                order=max(int(order) + 1, 1),
                binselect=binselect,
                bins=bins,
            )
        )

    return RDMCPlotResults(
        cutoffs=cutoff_list,
        plots=plots,
        order=int(order),
        binselect=binselect,
    )

class RDMCPlot:
    """Class form of :func:`rdmcplot` (R2.7).

    A multi-cutoff design needs a THIRD column carrying each observation's cutoff, so this class takes
    ``cutoff_variable`` alongside the outcome and running variable.
    """

    def __init__(
        self,
        response=None,
        running=None,
        cutoff_variable=None,
        *,
        data=None,
        order: int = 1,
        binselect: str = "esmv",
        bins=None,
    ) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._cutoff_variable = cutoff_variable
        self._options = {"order": order, "binselect": binselect, "bins": bins}

    @classmethod
    def from_variables(cls, outcome: str, running: str, cutoff: str, data, **options):
        """Build from a frame and three column names (R3.2)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            cutoff_variable=data[cutoff].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, cutoff: str, **options):
        """Build from ``"y ~ x"`` plus the cutoff column name."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, cutoff, data, **options)

    def fit(self):
        """Run the estimator and return the results."""

        return rdmcplot(
            self._response,
            self._running,
            self._cutoff_variable,
            **self._options,
        )
