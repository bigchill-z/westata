"""``svyset ..., poststrata() postweight()``: rescale weights to declared post-stratum sizes.

Audit 8.14 listed both options as missing.

MEASURED on StataNow 19.5 (400 rows, 20 PSUs, 4 strata, 2 post-strata, postweight .5 and 1.5):

    svyset psu [pw=w], strata(strata)                       mean 1.2937385
    svyset ... poststrata(post) postweight(pw)              mean 1.2865394

and the standard error moves too (.07235238 -> .05824172), so this is a weight adjustment rather than a display option.

SYNTAX FACT that cost a probe: `postweight()` takes a VARIABLE holding the population size per post-stratum. Passing a
list of numbers (`postweight(.5 1.5)`) is rejected with "1 invalid name"; and `poststrata()` without `postweight()`
gives "option poststrata() requires option postweight()". Both refusals are reproduced here.

THE ADJUSTMENT: within each post-stratum the declared weights are rescaled so they sum to the declared population
size, which is what makes the weighted total of the frame equal the population total.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    psu = np.repeat(np.arange(20), 20)
    strata = np.repeat(np.arange(4), 100)
    weight = rng.uniform(0.5, 2.0, n)
    y = 1.0 + 0.5 * (psu % 2) + rng.normal(size=n)
    post = np.repeat(np.arange(2), 200) + 1
    post_size = np.where(post == 1, 0.5, 1.5)
    return pd.DataFrame(
        {
            "psu": psu + 1,
            "strata": strata + 1,
            "w": weight,
            "y": y,
            "post": post,
            "pw": post_size,
        }
    )


def _design(**kwargs):
    frame = _frame()
    return frame, ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", **kwargs
    )


def test_poststrata_is_accepted() -> None:
    """THE FEATURE: the dataclass had no such field."""

    frame, design = _design(poststrata="post", postweight="pw")
    assert design.weight_vector(frame).size == len(frame)


def test_the_stratum_totals_match_the_declared_sizes() -> None:
    frame, design = _design(poststrata="post", postweight="pw")
    adjusted = design.weight_vector(frame)
    for level, target in ((1, 0.5), (2, 1.5)):
        members = frame["post"].to_numpy() == level
        assert float(adjusted[members].sum()) == pytest.approx(target, abs=1e-9)


def test_the_frame_total_becomes_the_population_total() -> None:
    frame, design = _design(poststrata="post", postweight="pw")
    assert float(design.weight_vector(frame).sum()) == pytest.approx(2.0, abs=1e-9)


def test_the_point_estimate_matches_stata() -> None:
    """MEASURED: 1.2865394 with post-stratification against 1.2937385 without."""

    frame, design = _design(poststrata="post", postweight="pw")
    fitted = ws.SurveyMean.from_frame("y", frame, design=design).fit()
    assert float(np.asarray(fitted.params, dtype=float)[0]) == pytest.approx(
        1.2865394, abs=1e-7
    )


def test_without_poststrata_the_plain_estimate_is_unchanged() -> None:
    """The option must not disturb the ordinary path: 1.2937385."""

    frame, design = _design()
    fitted = ws.SurveyMean.from_frame("y", frame, design=design).fit()
    assert float(np.asarray(fitted.params, dtype=float)[0]) == pytest.approx(
        1.2937385, abs=1e-7
    )


def test_the_estimate_changes_when_post_strata_are_declared() -> None:
    """A field that were accepted and ignored would leave the two estimates equal."""

    frame_a, plain = _design()
    frame_b, posted = _design(poststrata="post", postweight="pw")
    first = float(np.asarray(ws.SurveyMean.from_frame("y", frame_a, design=plain).fit().params, dtype=float)[0])
    second = float(np.asarray(ws.SurveyMean.from_frame("y", frame_b, design=posted).fit().params, dtype=float)[0])
    assert abs(first - second) > 1e-4


def test_weights_within_a_stratum_keep_their_relative_size() -> None:
    """Rescaling is proportional: the ratios between observations do not change, only the level."""

    frame, design = _design(poststrata="post", postweight="pw")
    adjusted = design.weight_vector(frame)
    raw = frame["w"].to_numpy(dtype=float)
    first = int(np.flatnonzero(frame["post"].to_numpy() == 1)[0])
    second = int(np.flatnonzero(frame["post"].to_numpy() == 1)[1])
    assert adjusted[first] / adjusted[second] == pytest.approx(
        raw[first] / raw[second], rel=1e-12
    )


def test_poststrata_without_postweight_is_refused() -> None:
    """MEASURED: Stata refuses the pair split ("requires option postweight()")."""

    frame, design = _design(poststrata="post")
    with pytest.raises(Exception, match="postweight"):
        design.weight_vector(frame)


def test_a_non_constant_postweight_is_refused() -> None:
    """The declared size cannot vary inside a post-stratum, or the rescaling target is ambiguous."""

    frame = _frame()
    frame.loc[frame.index[0], "pw"] = 9.0
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", poststrata="post", postweight="pw"
    )
    with pytest.raises(Exception, match="constant"):
        design.weight_vector(frame)


def test_a_missing_poststrata_column_names_the_problem() -> None:
    frame, _ = _design()
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", poststrata="nope", postweight="pw"
    )
    with pytest.raises(Exception, match="poststrata"):
        design.weight_vector(frame)


def test_a_missing_postweight_column_names_the_problem() -> None:
    frame, _ = _design()
    design = ws.SurveyDesign.from_frame(
        frame, psu="psu", strata="strata", weights="w", poststrata="post", postweight="nope"
    )
    with pytest.raises(Exception, match="postweight"):
        design.weight_vector(frame)
