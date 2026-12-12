"""A single place that builds figures for every `plot()` in the package.

THE DOUBLE-FIGURE BUG THIS SOLVES

In a Jupyter cell (including VS Code's, which uses the same inline backend), calling
``ws.ac_table(series).plot()`` showed TWO images. Two independent renderers fire:

  1. the inline backend draws every figure still REGISTERED in pyplot when the cell ends;
  2. the returned ``Figure`` is also displayed, because it is the cell's expression value.

Building with ``plt.subplots`` puts the figure in that registry, so both paths ran.

WHY THE FIX IS "DEREGISTER", NOT "BUILD A BARE Figure()"

A ``matplotlib.figure.Figure()`` constructed directly is never registered, which also fixes the
duplication -- but it comes with a ``FigureCanvasBase``, whose ``print_figure`` is not a real
renderer. The inline backend goes through the canvas, so an interactive session could end up with a
figure it cannot draw. ``plt.subplots`` gives a fully working canvas (``FigureCanvasAgg`` or the
backend's own); destroying only its *manager* removes it from the registry and leaves the canvas --
and therefore display, savefig and show -- intact.

``make_figure``/``make_axes``/``release`` centralise that, so every entry point behaves the same and a
future plotting function cannot reintroduce the bug by forgetting the step.
"""

from __future__ import annotations

from typing import Any

__all__ = ["apply_style", "make_axes", "make_figure", "release", "release_all"]

#: Grid alpha and linewidth shared by every plot. `irf_graph`, `ac_table` and the rest already
#: used these values; `fcast_graph` drew no grid at all, which was one of the inconsistencies.
_GRID_ALPHA = 0.3
_GRID_LINEWIDTH = 0.6


def apply_style(axis: Any, *, grid: bool = True) -> None:
    """Give an axes this package's house style, so every entry point looks the same.

    Kept in one function because the alternatives drifted: measured across `fcast_graph`,
    `irf_graph`, `ac_table`, `pac_table` and `avplots_table`, `fcast_graph` was the only one
    drawing NO grid, and `ac_table`/`pac_table` set their reference line to plain ``black`` while
    the others used ``0.7``. A reader flipping between two plots should not have to re-learn the
    frame.

    Only the FRAME is set here. Colours of the data themselves stay with each plot, because a
    correlogram's reference line and a forecast's confidence band are not the same object.
    """

    if grid:
        axis.grid(True, alpha=_GRID_ALPHA, linewidth=_GRID_LINEWIDTH)
    else:
        axis.grid(False)
    # A light reference line at zero, matching the other entries; `axhline` is only added when the
    # plot actually draws one, so this function does not invent content.
    axis.tick_params(labelsize=9)



def _pyplot() -> Any:
    """Import pyplot lazily, so matplotlib stays an optional dependency."""

    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - only without the extra
        raise ImportError(
            "westata plots need matplotlib: pip install 'westata[plot]'"
        ) from exc
    return plt


def release(figure: Any) -> Any:
    """Remove ``figure`` from pyplot's registry WITHOUT destroying it.

    Returns the same figure so callers can write ``return release(figure)``.

    THE CANVAS IS RE-BOUND AFTER DEREGISTERING. ``Gcf.destroy`` is documented as
    destroying the *manager*, and on matplotlib <= 3.10 the figure keeps the working
    backend canvas it was built with. On 3.11 it also drops ``canvas`` back to
    ``FigureCanvasBase``, which has no ``print_png``/``print_figure``::

        AttributeError: 'FigureCanvasBase' object has no attribute 'print_png'

    That is the exact failure this module exists to prevent (see the module
    docstring: "an interactive session could end up with a figure it cannot draw").
    ``savefig`` happened to keep working because it re-binds a canvas on demand, so
    the regression would have stayed invisible until something rendered through the
    canvas directly -- the inline backend does exactly that.

    So after deregistering, if the canvas fell back to the base class, attach a real
    Agg canvas. Re-binding is free (the figure is already built) and keeps the
    module's promise on every matplotlib version.
    """

    try:
        from matplotlib._pylab_helpers import Gcf
    except ImportError:  # pragma: no cover - very old matplotlib
        return figure
    manager = Gcf.get_fig_manager(figure.number) if hasattr(figure, "number") else None
    if manager is not None:
        Gcf.destroy(manager)
    return _ensure_drawable_canvas(figure)


def _ensure_drawable_canvas(figure: Any) -> Any:
    """Give ``figure`` a real rendering canvas if deregistering left it bare."""

    canvas = getattr(figure, "canvas", None)
    if canvas is None or type(canvas).__name__ != "FigureCanvasBase":
        return figure
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
    except ImportError:  # pragma: no cover - no Agg backend available
        return figure
    try:
        FigureCanvasAgg(figure)
    except Exception:  # pragma: no cover - never break plotting over this
        return figure
    return figure


def _fall_back_to_agg(exc: BaseException) -> bool:
    """Switch matplotlib to its headless Agg backend after an interactive-backend failure.

    WHY THIS EXISTS. On Windows the default backend is TkAgg, and ``plt.subplots``
    opens a real Tk window. ``_tkinter.TclError: Can't find a usable init.tcl`` --
    raised whenever Tcl/Tk is missing, a venv was built without it, or the process
    has no display -- turned every ``plot()`` into a hard crash, and it surfaced in
    the test suite on the SECOND figure of a file, which reads like an ordering bug
    rather than an environment one. A plotting helper should not be able to bring
    down a caller that only wants numbers on a figure it will ``savefig``.

    Only the failure itself is caught, and only for these two exception classes;
    Agg is always available where matplotlib is installed.
    """

    import matplotlib

    name = "TclError"
    if not isinstance(exc, (ImportError, RuntimeError)):
        # ``_tkinter.TclError`` subclasses Exception, not RuntimeError, so match it
        # by name -- importing tkinter to test it would reintroduce the failure.
        if type(exc).__name__ != name:
            return False
    try:
        matplotlib.use("Agg", force=True)
    except Exception:  # pragma: no cover - an import-time backend change
        return False
    return True


def make_figure(*, figsize: Any = None) -> tuple[Any, Any]:
    """One figure plus one axis, created with a real canvas and then deregistered.

    An interactive backend that cannot start (no display, no Tcl/Tk) falls back to
    Agg, which still renders through ``savefig``; it only loses the pop-up window.
    """

    plt = _pyplot()
    try:
        figure, axis = plt.subplots(figsize=figsize)
    except BaseException as exc:  # noqa: BLE001 - re-raised unless it is the Tk failure
        if not _fall_back_to_agg(exc):
            raise
        plt = _pyplot()
        figure, axis = plt.subplots(figsize=figsize)
    return release(figure), axis


def make_axes(rows: int, columns: int, *, figsize: Any = None) -> tuple[Any, list[Any]]:
    """A grid of axes as a flat list, deregistered the same way."""

    plt = _pyplot()
    try:
        figure, array = plt.subplots(rows, columns, figsize=figsize, squeeze=False)
    except BaseException as exc:  # noqa: BLE001 - same headless fallback as make_figure
        if not _fall_back_to_agg(exc):
            raise
        plt = _pyplot()
        figure, array = plt.subplots(rows, columns, figsize=figsize, squeeze=False)
    flat = [array[row][column] for row in range(rows) for column in range(columns)]
    return release(figure), flat


def release_all() -> None:
    """Close every registered figure -- for tests and for callers who want a clean slate."""

    _pyplot().close("all")
