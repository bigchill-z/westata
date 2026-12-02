"""`vecstable, graph` -- the summary sentence and the figure.

Two gaps measured against StataNow 19.5 on `vec logmr logy r, lags(2) rank(1)`
(three variables, cointegrating rank 1):

1. THE SENTENCE WAS HARD-CODED SINGULAR. Stata prints

       The VECM specification imposes 2 unit moduli.

   because the specification fixes K - r = 3 - 1 = 2 unit roots. westata printed "imposes a unit
   modulus" for every specification, so a rank-1 three-variable fit -- the ordinary case -- read
   wrong.

2. THERE WAS NO GRAPH. Stata's `graph` option draws the eigenvalues in the complex plane with the
   unit circle behind them. The point estimates themselves were already exact:

       |  1          | 1        |
       |  1          | 1        |
       | -.5157259   | .515726  |
       | -.2965181   | .296518  |
       |  .08644815 + .1969257i | .215065 |
       |  .08644815 - .1969257i | .215065 |
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\statapy\_vec_data.dta"

pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="_vec_data.dta is not available"
)


@pytest.fixture(scope="module")
def stable():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    fitted = ws.VECM(frame[["logmr", "logy", "r"]], coint_rank=1, lags=2).fit()
    return ws.vec_stable(fitted)


@pytest.fixture(autouse=True)
def _close():
    plt.close("all")
    yield
    plt.close("all")


def test_the_eigenvalues_match_stata(stable) -> None:
    moduli = sorted(round(float(value), 6) for value in stable.modulus)
    expected = sorted([1.0, 1.0, 0.515726, 0.296518, 0.215065, 0.215065])
    assert np.allclose(moduli, expected, atol=1e-6)


def test_the_unit_moduli_count_is_plural_when_there_are_two(stable) -> None:
    """K - r = 2 for a three-variable rank-1 VECM; the old text said 'a unit modulus'."""

    text = str(stable)
    assert "2 unit moduli" in text
    assert "a unit modulus" not in text


def test_the_plot_builds(stable) -> None:
    figure = stable.plot()
    assert figure is not None
    assert len(figure.axes) == 1


def test_the_plot_is_deregistered_from_pyplot(stable) -> None:
    plt.close("all")
    stable.plot()
    assert plt.get_fignums() == []


def test_the_plot_draws_every_eigenvalue(stable) -> None:
    figure = stable.plot()
    axis = figure.axes[0]
    # One scatter collection holding all six points.
    offsets = axis.collections[0].get_offsets()
    assert len(offsets) == len(stable.eigenvalues)


def test_the_unit_root_sits_on_the_circle(stable) -> None:
    """The imposed unit roots are points at |z| = 1, not inside the circle."""

    figure = stable.plot()
    offsets = np.asarray(figure.axes[0].collections[0].get_offsets())
    radii = np.hypot(offsets[:, 0], offsets[:, 1])
    assert np.any(np.abs(radii - 1.0) < 1e-8)


def test_unit_circle_can_be_switched_off(stable) -> None:
    figure = stable.plot(unit_circle=False)
    # Only the two axis lines remain when the circle is not drawn.
    assert len(figure.axes[0].lines) == 2
