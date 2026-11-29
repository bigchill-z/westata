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
from westata.postestimation.fcast import FcastResults


def fcast_graph(
    result: FcastResultss,
    *,
    variables: Sequence[str] | None = None,
    confidence_bands: bool = True,
    observed: Any = None,
    differences: bool = False,
    ax: Any = None,
    title: str | None = None,
) -> Any:
    """Graph dynamic forecasts, their confidence bands and optionally the observed values.

    Parameters
    ----------
    result:
        The :class:`~westata.postestimation.fcast.FcastResult` from ``fcast_compute``.
    variables:
        Which forecasted variables to draw; ``None`` means every one. Stata takes this as the
        positional ``forecast_varlist``.
    confidence_bands:
        Whether to draw the confidence bands. Stata spells the off switch ``noci``; this package
        names the positive side, as ``irf_graph`` does.
    observed:
        ``observed``: an array of observed values to overlay, aligned so that row 0 is the
        first forecast period, OR the number of pre-forecast observations to append from a
        frame. When omitted, no observed series is drawn -- Stata's default.
    differences:
        ``differences``: draw the first-differenced forecasts instead. Refused when the
        result has none, because a ``var`` fit cannot produce them.
    ax:
        Draw into this ``Axes`` (one variable only), instead of building a figure.
    title:
        Override the figure title.

    Returns
    -------
    The matplotlib ``Figure``, or the ``Axes`` when ``ax=`` was supplied.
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
        figure, axes = plt.subplots(
            1, len(chosen), figsize=(4.2 * len(chosen), 3.4), squeeze=False
        )
        axes = list(axes[0])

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
        axis.legend(fontsize=7, frameon=False)

    if title is not None:
        figure.suptitle(title)
    elif not differences:
        figure.suptitle(
            f"Dynamic forecasts, prefix {result.prefix!r}, {result.steps} step(s)"
        )
    else:
        figure.suptitle("Dynamic forecasts of the first differences")

    if ax is None:
        figure.tight_layout()
        return figure
    return ax
