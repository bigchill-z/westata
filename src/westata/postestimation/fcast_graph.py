"""Stata's ``fcast graph`` -- plot the forecasts ``fcast compute`` produced.

Read from ``fcast_graph.sthlp``:

    fcast graph forecast_varlist [, noci observed differences
                                    lpattern() ciopts() oattern() ... ]

* Stata's ``noci`` suppresses the confidence bands; by default they are drawn, and this
  package exposes the positive side as ``confidence_bands=True``.
* ``observed`` adds the observed values of the predicted variables; by default they are absent.
* ``differences`` graphs the first-differenced forecasts instead, and is available only for
  forecasts computed after ``vec``. It IMPLIES ``noci`` (``fcast_graph.sthlp:28-29``).

The graph is one panel per forecasted variable, which is what Stata's ``graph combine``
produces from ``fcast graph`` -- ``fcast_graph.sthlp:40-44`` says the remaining options are the
ordinary ``twoway`` ones applied to the combined graph.

THERE IS NO SEPARATE PLOT CALL TO REMEMBER. ``FcastResult.plot()`` forwards here, matching the
``XXX_table(result).plot()`` shape the rest of this package uses.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from westata.errors import ConsistencyError
from westata.plotting import apply_style, make_axes, release
from westata.postestimation.fcast import FcastResults


def fcast_graph(
    result: FcastResultss,
    *,
    variables: Sequence[str] | None = None,
    confidence_bands: bool = True,
    observed: Any = None,
    differences: bool = False,
    same_y: bool = True,
    grid: bool = True,
    figsize: tuple[float, float] | None = None,
    save: str | None = None,
    ax: Any = None,
    title: str | None = None,
) -> Any:
    """Stata's ``fcast graph``: plot ``fcast compute`` forecasts.

    One panel per forecasted variable, as Stata's ``graph combine`` produces.
    Stata's ``noci`` suppresses the bands (here ``confidence_bands=False``),
    ``observed`` overlays the actual series, and ``differences`` graphs the
    first-differenced forecasts, which implies ``noci`` and is available
    only after ``vec``. ``FcastResults.plot()`` forwards here, so there is
    no separate plot call to remember.

    Parameters
    ----------
    result : FcastResults
        The result from ``fcast_compute``.
    variables : sequence of str or None, optional
        Which forecasted variables to draw; ``None`` means all. Stata's
        positional ``forecast_varlist``.
    confidence_bands : bool, default=True
        Draw the confidence bands. ``False`` is Stata's ``noci``.
    observed : array-like or None, optional
        Observed values to overlay, aligned so row 0 is the first forecast
        period, shaped ``(rows, neqs)``. ``None`` draws none (Stata's default).
    differences : bool, default=False
        Stata's ``differences``: draw first-differenced forecasts. Refused
        when the result has none (a ``var`` fit); implies ``noci``.
    same_y : bool, default=True
        Share one y range across every panel, as Stata does. With
        independent scales equal-sized movements look unequal; pass
        ``False`` for independent scales.
    grid : bool, default=True
        Light grid in each panel. On by default, as in every other plot here.
    figsize : tuple of float or None, optional
        Figure size; defaults to a row sized to the number of panels.
    save : str or None, optional
        Write the figure to this path before returning it.
    ax : matplotlib axis or None, optional
        Draw into this axis (one variable only) instead of building a figure.
    title : str or None, optional
        Override the figure title.

    Returns
    -------
    matplotlib.figure.Figure or matplotlib.axes.Axes
        The figure, or the axis when ``ax`` was supplied.

    Raises
    ------
    ConsistencyError
        Unknown variable, ``differences`` with no differenced forecasts,
        ``ax`` with more than one variable, or an ``observed`` array whose
        column count does not match the result.
    ImportError
        When ``matplotlib`` is not installed.

    See Also
    --------
    fcast_compute : Produce the forecasts this plots.
    irf_graph : The analogous IRF plotting entry point.

    Notes
    -----
    Mirrors Stata's ``fcast graph`` (``fcast_graph.sthlp``): options and
    ``differences``-implies-``noci`` follow the help file; panel layout is
    measured against StataNow 19.5 output. No exact figure equality is
    claimed.

    Examples
    --------
    Pseudocode (not executed)::

        result = fcast_compute(fit, "f_", steps=10)
        figure = fcast_graph(result, variables=["y1", "y2"], observed=obs)
        # Stata: fcast graph f_y1 f_y2, observed
    """

    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - exercised only without the extra
        raise ImportError(
            "fcast_graph() needs matplotlib: pip install 'westata[plot]'"
        ) from exc

    if differences:
        if result.differences is None:
            raise ConsistencyError(
                "fcast_graph: differences= needs first-differenced forecasts, which only a "
                "`vec` fit produces; this result carries none"
            )
        values = np.asarray(result.differences, dtype=float)
        # fcast_graph.sthlp:28-29 -- differences implies noci.
        confidence_bands = False
    else:
        values = np.asarray(result.values, dtype=float)

    chosen = list(result.names) if variables is None else [str(v) for v in variables]
    unknown = [name for name in chosen if name not in result.names]
    if unknown:
        raise ConsistencyError(
            f"fcast_graph: {unknown} is not a forecasted variable; the result has "
            f"{list(result.names)}"
        )

    if ax is not None and len(chosen) != 1:
        raise ConsistencyError(
            f"fcast_graph: ax= needs exactly one variable; got {len(chosen)}"
        )

    steps = np.arange(1, int(result.steps) + 1)
    positions = [result.names.index(name) for name in chosen]

    if ax is not None:
        axes = [ax]
        figure = ax.figure
    else:
        # GOES THROUGH westata.plotting so the figure is DEREGISTERED from pyplot. Building it with
        # plt.subplots left it registered, and the inline backend then drew it a second time when
        # the cell returned the same figure -- the duplicate that `plot()` already had to fix.
        figure, axes = make_axes(
            1, len(chosen), figsize=figsize or (4.2 * len(chosen), 3.4)
        )

    for axis, position, name in zip(axes, positions, chosen):
        line, = axis.plot(steps, values[:, position], marker="o", markersize=3, label="forecast")
        if confidence_bands:
            axis.fill_between(
                steps,
                result.lower[:, position],
                result.upper[:, position],
                alpha=0.25,
                color=line.get_color(),
                linewidth=0,
                label=f"{int(round(result.level * 100))}% CI",
            )
        if observed is not None:
            overlay = np.asarray(observed, dtype=float)
            if overlay.ndim == 1:
                overlay = overlay.reshape(-1, 1)
            if overlay.shape[-1] != len(result.names):
                raise ConsistencyError(
                    f"fcast_graph: observed= has {overlay.shape[-1]} column(s) but the result "
                    f"has {len(result.names)} variable(s)"
                )
            if overlay.shape[0]:
                spans = np.arange(1, overlay.shape[0] + 1)
                axis.plot(spans, overlay[:, position], color="0.35", linewidth=1.2,
                          marker="s", markersize=2.5, label="observed")
        axis.set_xlabel("step")
        axis.set_ylabel(name)
        axis.axhline(0.0, color="0.7", linewidth=0.6, zorder=0)
        apply_style(axis, grid=grid)
        axis.legend(fontsize=7, frameon=False)

    if title is not None:
        figure.suptitle(title)
    elif not differences:
        # THE SUPTITLE MUST SAY WHAT THE PANELS SHOW. The old text repeated the internal prefix and
        # the step count -- "Dynamic forecasts, prefix 'f_', 10 step(s)" -- which restates the
        # request instead of describing the content. Name the forecasted variables, which is what
        # a reader needs, and keep the horizon as a subordinate detail.
        figure.suptitle(
            f"Forecasts of {', '.join(chosen)}" if chosen else "Dynamic forecasts"
        )
    else:
        figure.suptitle("Dynamic forecasts of the first differences")

    if ax is None:
        # ONE Y AXIS FOR EVERY PANEL, which is what Stata's `fcast graph` does and what
        # `irf_graph(same_y=...)` already does in this package. Without it each panel picks its own
        # range: on dinf/unem one panel reads -.04..04 and the other reads 0..08, so equal-sized
        # movements look different and a reader cannot compare panels by eye. Pass same_y=False for
        # independent scales.
        if same_y and len(axes) > 1:
            lows = [axis.get_ylim()[0] for axis in axes]
            highs = [axis.get_ylim()[1] for axis in axes]
            for axis in axes:
                axis.set_ylim(min(lows), max(highs))
        # EQUAL PANEL HEIGHT AS WELL. `constrained_layout` gives every axes the same box; plain
        # tight_layout leaves them unequal when the y-tick labels differ in width.
        figure.set_layout_engine("constrained")
        if save is not None:
            figure.savefig(save, bbox_inches="tight")
        return figure
    return ax
