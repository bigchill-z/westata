"""R1.3 naming for the RD command, and R1.4's take-the-numbers-out requirement.

Before this, one command had three spellings (`rdrobust`, `rd_robust`, `RDRobust`), two classes used
different casings for the same `RD` abbreviation (`RDRobust` vs `RdFuzzy`), and the result type was
exported under both `RdRobustResult` and `RdRobustResults`.
"""

from __future__ import annotations

import inspect
import warnings

import numpy as np
import pytest

import westata as ws

RNG = np.random.default_rng(20240607)
X = RNG.uniform(-1.0, 1.0, 400)
Y = 2.0 * (X > 0.0) + 0.3 * X + RNG.normal(scale=0.5, size=400)


def test_the_canonical_names_exist() -> None:
    for name in ("rdrobust", "RDRobust", "RDFuzzy", "RDRobustResults", "RDFuzzyResults"):
        assert hasattr(ws, name), name


def test_the_abbreviation_is_spelled_the_same_everywhere() -> None:
    """`RD`, not `Rd` -- the classes AND their result types must agree.

    `RdRobustResults` used to be the canonical spelling while the estimator class was `RDRobust`, so
    the module contradicted its own rule. Both are `RD` now.
    """
    assert ws.RDRobust.__name__ == "RDRobust"
    assert ws.RDFuzzy.__name__ == "RDFuzzy"
    assert ws.RDRobustResults.__name__ == "RDRobustResults"
    assert ws.RDFuzzyResults.__name__ == "RDFuzzyResults"


def test_the_old_spellings_survive_as_aliases() -> None:
    """Removing them outright would break callers; R1.3 wants one NAME, not one surviving symbol."""
    assert ws.RdFuzzy is ws.RDFuzzy
    assert ws.RdFuzzyResults is ws.RDFuzzyResults
    assert ws.RdRobustResults is ws.RDRobustResults
    assert ws.RdRobustResult is ws.RDRobustResults
    assert ws.rd_robust is ws.rdrobust


def test_the_two_function_spellings_are_one_object() -> None:
    assert ws.rd_robust is ws.rdrobust
    assert inspect.signature(ws.rd_robust) == inspect.signature(ws.rdrobust)


def test_rd_robust_results_exposes_to_dict_and_to_frame() -> None:
    result = ws.rdrobust(Y, X, cutoff=0.0)
    payload = result.to_dict()
    assert isinstance(payload, dict) and payload
    assert {"tau", "se", "pvalue"} <= set(payload)
    assert all(
        not isinstance(value, np.ndarray) for value in payload.values()
    ), "to_dict must not hand back arrays"
    frame = result.to_frame()
    assert frame.shape[0] == 1
    assert "tau" in frame.columns


def test_rdfuzzy_results_exposes_to_frame_too() -> None:
    assert hasattr(ws.RDFuzzyResults, "to_frame")
    assert hasattr(ws.RDFuzzyResults, "to_dict")


def test_the_class_form_is_available_besides_the_function() -> None:
    """R2.7: an e-class command needs a class form, with fit()."""
    for klass in (ws.RDRobust, ws.RDFuzzy):
        assert hasattr(klass, "fit")
        assert hasattr(klass, "from_variables")
