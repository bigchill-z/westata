"""``rdmcplot`` is the plotting companion of Stata's ``rdmc``: it draws the binned means per cutoff.

Its arithmetic is rdplot applied to each cutoff's subsample, so it is implemented by looping rdplot --
which is already exact (all eight binselect rules match Stata). No new estimation code is needed, and
inventing one would risk disagreeing with rdplot.

Notes
-----
Stata correspondence: ``rdmulti/rdmcplot.ado``. Numerical consistency: all plotting data come
from :func:`westata.rdplot`, whose eight ``binselect`` rules are measured to match Stata;
this module adds no arithmetic of its own.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from westata.estimators.rdplot import rdplot


class RDMCPlotResults:
    """Outcome of ``rdmcplot``: one binned-plot payload per cutoff (Stata ``rdmcplot``).

    Attributes
    ----------
    cutoffs : list of float
        Distinct cutoffs, one plot per entry.
    plots : list of RDPlotResults
        One per-cutoff binned-plot result, in the same order as ``cutoffs``.
    order : int
        Local-polynomial order used for the per-cutoff fits.
    binselect : str
        Bin-selection rule forwarded to each ``rdplot`` call; one of the eight values documented
        in :func:`westata.rdplot`. Enum source:
        ``westata.estimators.rdplot.BINSELECT_METHODS``.
    ci : float or None
        Confidence level for per-bin intervals; ``None`` draws no intervals.
    shade, nobins, nopoly, noxline : bool
        Graphing switches: shaded intervals, no scatter, no polynomial lines, no cutoff lines.

    See Also
    --------
    rdmcplot : Compute this result.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmcplot.ado``. Numerical consistency: plotting data come
    from the exact-per-``binselect`` :func:`westata.rdplot` loop; no separate numerical claim.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdmcplot(y, x, cvar, binselect="esmv")   # Stata: rdmcplot y x, cvar(cvar)
        res.plots[0].bins_left
    """

    def __init__(
        self,
        *,
        cutoffs: list[float],
        plots: list,
        order: int,
        binselect: str,
        ci: float | None = None,
        shade: bool = False,
        nobins: bool = False,
        nopoly: bool = False,
        noxline: bool = False,
    ) -> None:
        self.cutoffs = cutoffs
        self.plots = plots
        self.order = order
        self.binselect = binselect
        #: layer switches from the ado's graphing option block
        self.ci_level = float(ci) if ci else 0.0
        self.shade = bool(shade)
        self.nobins = bool(nobins)
        self.nopoly = bool(nopoly)
        self.noxline = bool(noxline)
        #: filled in by ``rdmcplot()`` when it draws the graph (``plot=True``, the default)
        self.figure = None
        self.axis = None

    def to_dict(self) -> dict:
        """The per-cutoff bin counts and binned means as a plain dict (Stata ``rdmcplot``)."""

        return {
            "cutoffs": list(self.cutoffs),
            "order": self.order,
            "binselect": self.binselect,
            "plots": [plot.to_dict() for plot in self.plots],
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per bin, tagged by cutoff and side (Stata ``rdmcplot``)."""

        frames = []
        for cutoff, plot in zip(self.cutoffs, self.plots):
            frame = plot.to_frame()
            frame.insert(0, "cutoff", cutoff)
            frames.append(frame)
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    # ---------------------------------------------------------------- drawing
    def plot(
        self,
        *,
        hide: bool = False,
        nodraw: bool = False,
        title: str | None = None,
        graph_options: dict | None = None,
    ):
        """Draw one RD plot per cutoff, each in its own colour (Stata ``rdmcplot``).

        ``rdmcplot.ado`` 481-495 builds three layers per cutoff, all sharing that cutoff's colour: a
        scatter of the bin means, a polynomial line on each side, and a dashed vertical line at the
        cutoff. ado 578-586 then selects which of those actually appear:

        * ``nobins``/``noscatter`` -- fit lines (+ intervals) only;
        * ``nopoly`` -- scatter (+ intervals) only;
        * ``noxline`` -- drop the dashed cutoff lines;
        * ``nodraw``/``hide`` -- nothing at all.

        ``ci`` adds an interval layer, forwarded from ``rdplot`` per cutoff.
        """

        if hide or nodraw:
            return None, None

        from westata.plotting import apply_style, make_figure

        figure, axis = make_figure()
        options = dict(graph_options or {})
        # Stata cycles `color' per cutoff. Distinct hues rather than a grey ramp: with more than two
        # cutoffs the whole point is telling the groups apart.
        colours = ["#1f4e79", "#b3452b", "#2f7d4f", "#7a4ba6", "#a17a12", "#3f8fa8"]

        for index, (cutoff, plot) in enumerate(zip(self.cutoffs, self.plots)):
            colour = colours[index % len(colours)]
            if not self.nobins:
                if plot.ci_level > 0 and plot.ci_left is not None:
                    for centers, (low, high) in (
                        (plot.centers_left, plot.ci_left),
                        (plot.centers_right, plot.ci_right),
                    ):
                        axis.fill_between(
                            centers, low, high, color=colour, alpha=0.18, linewidth=0.0
                        )
                axis.scatter(
                    np.concatenate([plot.centers_left, plot.centers_right]),
                    np.concatenate([plot.means_left, plot.means_right]),
                    s=16,
                    color=colour,
                    zorder=3,
                    label=f"Bin mean, c = {cutoff:g}",
                    **options,
                )
            if not self.nopoly:
                if plot.fit_left is not None:
                    grid, values = plot.fit_left
                    axis.plot(grid, values, color=colour, linewidth=1.3)
                if plot.fit_right is not None:
                    grid, values = plot.fit_right
                    axis.plot(grid, values, color=colour, linewidth=1.3)
            if not self.noxline:
                axis.axvline(cutoff, color=colour, linewidth=1.0, linestyle="--")

        axis.set_xlabel("Running variable")
        axis.set_ylabel("Outcome")
        axis.set_title(title if title is not None else "RD plots with multiple cutoffs")
        if not self.nobins:
            axis.legend(fontsize=8, frameon=False)
        apply_style(axis)
        return figure, axis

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
    ci: float | None = None,
    shade: bool = False,
    nobins: bool = False,
    nopoly: bool = False,
    noscatter: bool = False,
    noxline: bool = False,
    nodraw: bool = False,
    hide: bool = False,
    plot: bool = True,
) -> RDMCPlotResults:
    """Stata's ``rdmcplot``: the binned-plot data for each cutoff in a multi-cutoff design.

    The graphing options are the ado's own set (``rdmcplot.ado`` line 17). ``ci``/``shade`` are
    passed straight through to every per-cutoff ``rdplot`` call (ado 506), ``noxline`` drops the
    vertical cutoff lines (ado 489), and ``nodraw`` draws nothing at all (ado 577).

    ``nobins`` and ``noscatter`` both mean "drop the scatter layer", and ``nopoly`` drops the
    polynomial lines; the layer choice is ado 578-586:

    =====================  ==========================================
    options                layers drawn
    =====================  ==========================================
    (none)                 scatter + fit lines + intervals
    ``nobins``/``noscatter``  fit lines + intervals
    ``nopoly``             scatter + intervals
    ``nodraw``             nothing at all
    =====================  ==========================================

    ``nobins`` and ``nopoly`` together are rejected (ado 332-333).

    Parameters
    ----------
    response : array_like
        Outcome values.
    running : array_like
        Running variable.
    cutoff_variable : array_like
        Per-observation cutoff column (``cvar()``), or a list of distinct cutoff values; in the
        latter case observations are assigned to the nearest cutoff.
    order : int, default=1
        Local-polynomial order; each per-cutoff ``rdplot`` uses ``order + 1``.
    binselect : {'es', 'esmv', 'espr', 'esmvpr', 'qs', 'qsmv', 'qspr', 'qsmvpr'}, default='esmv'
        Bin-selection rule forwarded to each ``rdplot`` call. Enum source:
        ``westata.estimators.rdplot.BINSELECT_METHODS``.
    bins : int, optional
        Fixed bin count per side, overriding ``binselect`` (Stata ``nbins()``).
    ci : float, optional
        Confidence level for per-bin intervals (Stata ``ci()``); ``None`` disables them.
    shade : bool, default=False
        Draw intervals as a shaded band instead of capped bars (Stata ``shade``).
    nobins : bool, default=False
        Drop the scatter layer (Stata ``nobins``/``noscatter``).
    noscatter : bool, default=False
        Drop the scatter layer (Stata ``nobins``/``noscatter``).
    nopoly : bool, default=False
        Drop the polynomial fit lines (Stata ``nopoly``).
    noxline : bool, default=False
        Drop the vertical cutoff lines (Stata ``noxline``).
    nodraw : bool, default=False
        Draw nothing at all (Stata ``nodraw``).
    hide : bool, default=False
        Suppress drawing without changing the computed plot data.
    plot : bool, default=True
        Draw the combined figure and attach it as ``result.figure``/``result.axis``.

    Returns
    -------
    RDMCPlotResults
        Carries ``cutoffs``, one ``RDPlotResults`` per cutoff in ``plots``, and the graphing
        switches; ``figure``/``axis`` hold the combined graph when ``plot=True``.

    Raises
    ------
    ValueError
        If ``nobins``/``noscatter`` is combined with ``nopoly`` (ado 332-333), or if
        ``binselect`` is not one of the eight supported rules.

    See Also
    --------
    rdmc : Estimate the multi-cutoff effects that are plotted here.
    rdplot : The per-cutoff binning engine.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmcplot.ado`` lines 17, 489, 506, 577, 578-586. Numerical
    consistency: all plotted numbers come from :func:`westata.rdplot`, whose ``binselect`` rules
    are measured against Stata; this function only selects layers.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdmcplot(y, x, cvar, binselect="esmv")   # Stata: rdmcplot y x, cvar(cvar)
        res.figure
    """

    if (nobins or noscatter) and nopoly:
        raise ValueError(
            "rdmcplot: noscatter/nobins cannot be combined with nopoly -- that would leave nothing "
            "to draw (rdmcplot.ado 332-333)"
        )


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
                # ado 506 forwards ci() and shade to every per-cutoff rdplot call, then draws
                # with `hide` because rdmcplot builds one combined graph of its own.
                ci=ci,
                shade=shade,
                hide=True,
            )
        )

    result = RDMCPlotResults(
        cutoffs=cutoff_list,
        plots=plots,
        order=int(order),
        binselect=binselect,
        ci=ci,
        shade=shade,
        nobins=bool(nobins or noscatter),
        nopoly=nopoly,
        noxline=noxline,
    )
    result.figure, result.axis = (
        result.plot(hide=hide, nodraw=nodraw) if plot else (None, None)
    )
    return result

class RDMCPlot:
    """Class form of :func:`rdmcplot` (Stata ``rdmcplot``).

    A multi-cutoff design needs a THIRD column carrying each observation's cutoff, so this class takes
    ``cutoff_variable`` alongside the outcome and running variable.

    Attributes
    ----------
    response, running : array-like
        Outcome and running variables.
    cutoff_variable : array-like
        Per-observation cutoff (Stata ``cvar()``).
    data : pandas.DataFrame or None
        Frame that ``from_variables``/``from_formula`` read from.
    order : int, default=1
        Local-polynomial order for the per-cutoff fits.
    binselect : str, default='esmv'
        Bin-selection rule; one of {'es', 'esmv', 'espr', 'esmvpr', 'qs',
        'qsmv', 'qspr', 'qsmvpr'}. Enum source:
        ``westata.estimators.rdplot.BINSELECT_METHODS``.
    bins : int or None
        Explicit number of bins; ``None`` lets ``binselect`` choose.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmcplot.ado``; see :func:`rdmcplot` for the layer rules and
    numerical-consistency statement.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDMCPlot.from_variables("y", "x", "cvar", data).fit()   # Stata: rdmcplot y x, cvar(cvar)
        res.plots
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
        """Build a multi-cutoff plot from a frame and three column names (Stata ``rdmcplot``)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            cutoff_variable=data[cutoff].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, cutoff: str, **options):
        """Build from ``"y ~ x"`` plus the cutoff column name (Stata ``rdmcplot``)."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, cutoff, data, **options)

    def fit(self):
        """Run the plotting estimator and return an :class:`RDMCPlotResults` (Stata ``rdmcplot``)."""

        return rdmcplot(
            self._response,
            self._running,
            self._cutoff_variable,
            **self._options,
        )
