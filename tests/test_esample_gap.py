"""``if e(sample)``: the estimation sample is KNOWN but not EXPOSED, and that is a gap.

WHAT STATA PROVIDES. ``e(sample)`` is a zero/one vector the length of the dataset marking which observations entered the
estimate. It is what makes ``if e(sample)`` work in later commands -- ``predict``, ``estat``, ``outreg2`` and so on all rely
on it to line predictions and residuals up with the original rows.

WHAT THIS PACKAGE DOES. It computes the sample correctly: a 100-row frame with three missing responses gives nobs = 97. But
nothing on the result says WHICH 97 rows were kept:

    frame index   r0, r1, r2, ... r99
    nobs          97
    resid length  97
    model_data.index  [0, 1, 2, ...]      <-- original labels gone

so a caller holding that frame cannot map the residuals back to rows. That was the problem e(sample) exists to solve, and it
is now solved by preserving the caller's labels on model_data instead of adding a second 0/1 vector.

HOW THIS FILE EVOLVED. Its first version pinned the DEFECT -- model_data shedding the caller's labels -- with a note that
failing would be the correct trigger to rewrite. It failed when linear.py:406 stopped resetting the index, and the tests below
now assert the fix instead. The other construction sites in panel_dynamic/panel_iv/panel_nonlinear still call
reset_index(drop=True) and are recorded as remaining work.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _labelled_frame(drop: int = 3) -> pd.DataFrame:
    """A 100-row frame with string row labels and some missing responses."""

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"r{i}" for i in range(n)])
    frame.loc[[f"r{i}" for i in range(drop)], "y"] = np.nan
    return frame


def test_the_sample_size_is_computed_correctly() -> None:
    """The part that WORKS: missing responses are dropped from the estimate."""

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    assert int(fitted.nobs) == 97
    assert len(fitted.resid) == 97


def test_the_sample_is_recoverable_without_a_separate_mask() -> None:
    """STAT'S e(sample) IS A SEPARATE 0/1 VECTOR; HERE THE FRAME'S INDEX PLAYS THAT ROLE.

    Neither approach is more correct -- what matters is that a caller can answer "which rows did you use?". Before the fix
    no attribute answered it. Now model_data.index does, which is why no esample attribute was added: a second vector would
    be a second source of truth for the same question, and the two could drift.

    If an ``esample`` attribute IS ever added, this test should be updated rather than deleted -- the question it asks is
    the one that matters, and the answer's SHAPE is allowed to change.
    """

    fitted = ws.Regress.from_formula("y ~ x", _labelled_frame(3)).fit()
    used = list(fitted.model_data.index)

    assert len(used) == int(fitted.nobs), "the index must cover exactly the estimation sample"
    assert len(set(used)) == len(used), "the retained rows must be distinct"


def test_model_data_now_carries_the_original_row_labels() -> None:
    """THE GAP IS CLOSED: model_data.index names the retained rows, so residuals map back to them.

    This test used to assert the OPPOSITE -- that the labels were lost and only positions remained -- and it was written
    that way deliberately, with a note that it would fail the moment the behaviour changed. It failed, so this is the
    rewrite.

    MEASURED BEFORE: a 100-row frame labelled r0..r99 with the response removed on r0/r1/r2 gave model_data.index
    [0, 1, 2], so a caller could not tell which 97 rows had been used.

    MEASURED AFTER: model_data.index is ['r3', 'r4', 'r5', ...], and resid[i] corresponds to model_data.index[i]. That is
    the alignment Stata's e(sample) provides, achieved without adding a second vector: the index IS the sample marker.
    """

    frame = _labelled_frame(3)
    fitted = ws.Regress.from_formula("y ~ x", frame).fit()
    index = list(fitted.model_data.index)

    assert int(fitted.nobs) == 97
    assert len(index) == 97
    assert index[:3] == ["r3", "r4", "r5"], (
        "the retained rows must be NAMEABLE; positions alone cannot be mapped back to the caller's frame"
    )
    assert "r0" not in index and "r1" not in index and "r2" not in index
    # every retained label must exist in the caller's frame and carry a non-missing response
    assert set(index).issubset(set(frame.index))
    assert frame.loc[index, "y"].notna().all()


def test_the_alignment_holds_for_a_default_index_too() -> None:
    """The convenient case must keep working, not merely the one that exposed the defect.

    With a RangeIndex the labels and the positions coincide, so this passed before the fix as well -- which is precisely why
    the defect went unnoticed. It is kept so the fix cannot be correct for labelled frames and wrong for plain ones.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x})
    frame.loc[:2, "y"] = np.nan
    fitted = ws.Regress.from_formula("y ~ x", frame).fit()

    assert int(fitted.nobs) == 97
    assert list(fitted.model_data.index[:3]) == [3, 4, 5]
    assert frame.loc[list(fitted.model_data.index), "y"].notna().all()


def test_the_panel_path_now_also_keeps_its_labels() -> None:
    """THE GAP IS CLOSED FOR PANELOLS TOO, and this replaces the test that pinned it open.

    PanelOLS needed a DIFFERENT fix from the other four sites: its frame goes through _panel_frame, which SORTS by
    (entity, time), so a row's position no longer identifies its original row and a positional restoration would attach the
    wrong labels. The panel key is the stable identity, so the constructor now records { (entity, time) -> caller label }
    and the estimation frame joins back on it.

    MEASURED BEFORE: a 50-row frame labelled obs0..obs49 gave model_data.columns ['id','t','y','x'] and index [0, 1, 2] --
    the caller's labels never entered the frame at all.

    MEASURED AFTER: with two responses dropped, nobs is 48 and model_data.index begins ['obs2','obs3','obs4',...] -- names
    from the caller's own frame.
    """

    rng = np.random.default_rng(11)
    rows = []
    for unit in range(1, 6):
        for period in range(1, 11):
            rows.append((unit, period, rng.normal(), rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "y", "x"], index=[f"obs{i}" for i in range(50)])
    frame.loc[["obs0", "obs1"], "y"] = np.nan

    fitted = ws.PanelOLS.from_formula("y ~ x", frame, entity="id", time="t").fit()

    assert int(fitted.nobs) == 48
    labels = list(fitted.model_data.index)
    assert len(labels) == 48
    assert all(str(label).startswith("obs") for label in labels), (
        f"the estimation frame must carry the caller's labels, got {labels[:3]}"
    )
    assert "obs0" not in labels and "obs1" not in labels, "the dropped rows must not appear"
    assert set(labels).issubset(set(frame.index))


def test_the_discrete_estimators_now_keep_their_labels() -> None:
    """LOGIT, PROBIT AND POISSON HAD THE SAME DEFECT, in discrete.py rather than linear.py.

    discrete.py:963 reset the caller's index before building the design, and discrete.py:1145 then recorded
    data.loc[kept_index].reset_index(drop=True) as the estimation frame -- the identical two-line pattern round 183 fixed in
    linear.py, which is why the same three-part fix applies: stash the original index, select with .iloc, write the labels
    back.

    MEASURED BEFORE: a 100-row frame labelled o0..o99 with three missing responses gave model_data.index [0, 1, 2] for all
    three estimators.

    MEASURED AFTER: nobs 97 and model_data.index ['o3', 'o4', 'o5'] for each of logit, probit and poisson.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    response = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-x))).astype(float)
    frame = pd.DataFrame({"y": response, "x": x}, index=[f"o{i}" for i in range(n)])
    frame.loc[["o0", "o1", "o2"], "y"] = np.nan

    for name in ("Logit", "Probit", "Poisson"):
        fitted = getattr(ws, name).from_formula("y ~ x", frame).fit()
        assert int(fitted.nobs) == 97, name
        labels = list(fitted.model_data.index)
        assert labels[:3] == ["o3", "o4", "o5"], f"{name} lost the caller's labels: {labels[:3]}"
        assert "o0" not in labels and "o1" not in labels, name
        assert set(labels).issubset(set(frame.index)), name


def test_sureg_now_keeps_the_callers_labels() -> None:
    """SYSTEMS ESTIMATORS HAD THE SAME LOSS, via systems.py:_subset.

    That helper ended with data.reset_index(drop=True) -- the same normalise-then-discard that linear.py and discrete.py
    did. MEASURED on a 60-row frame labelled o0..o59: sureg recorded model_data.index [0, 1, 2] with no o* labels.

    NOTE THE SHAPE: sureg reports nobs 120 for a 60-observation, two-equation system, but its model_data is (60, 4) -- one
    row per OBSERVATION, with both equations' variables as columns. So a positional restoration is valid here, unlike
    PanelOLS where sorting had already reordered the rows.

    MEASURED AFTER: model_data.index starts ['o0', 'o1', 'o2'].
    """

    rng = np.random.default_rng(11)
    n = 60
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    y2 = 2.0 + 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame(
        {"y1": y1, "y2": y2, "x1": x1, "x2": x2}, index=[f"o{i}" for i in range(n)]
    )

    fitted = ws.Sureg.from_formula(["y1 ~ x1", "y2 ~ x2"], frame).fit()

    assert int(fitted.nobs) == 120, "60 observations x 2 equations"
    assert fitted.model_data.shape == (60, 4), "one row per observation, not stacked"
    labels = list(fitted.model_data.index)
    assert labels[:3] == ["o0", "o1", "o2"], f"sureg lost the caller's labels: {labels[:3]}"
    assert set(labels) == set(frame.index)


def test_truncreg_now_keeps_the_callers_labels() -> None:
    """TRUNCREG DROPS ROWS TWICE -- outside the formula sample and outside the truncation limits -- and kept neither set of
    names.

    limited.py reset the caller's index at :1610 and again when recording the frame at :1621 and :1637. All three are gone.

    THE .loc-versus-.iloc TRAP APPEARED HERE IN THE OPPOSITE DIRECTION. Round 183's linear.py receives POSITIONS from patsy,
    so .iloc is right there. This estimator's build_design returns the frame's OWN INDEX, so the same substitution raised
    "invalid literal for int() with base 10: 'o0'" -- .loc is correct here and only the reset had to go. That is why the
    sites were read one at a time instead of swept.

    MEASURED: a 100-row frame labelled o0..o99 truncated at 0.5 gives nobs 70 and model_data.index starting
    ['o1', 'o2', 'o3'] -- the 30 observations below the limit are absent by NAME, not merely by count.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = np.maximum(1.0 + 0.5 * x + rng.normal(size=n), 0.5)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"o{i}" for i in range(n)])

    fitted = ws.Truncreg.from_formula("y ~ x", frame, lower=0.5).fit()

    labels = list(fitted.model_data.index)
    assert int(fitted.nobs) == len(labels)
    assert all(str(label).startswith("o") for label in labels), (
        f"truncreg lost the caller's labels: {labels[:3]}"
    )
    assert set(labels).issubset(set(frame.index))
    # every retained row must be at or above the truncation limit
    assert (frame.loc[labels, "y"] >= 0.5).all()


def test_gnbreg_keeps_the_callers_labels() -> None:
    """limited.py's OTHER from_formula paths now preserve labels too (round 189).

    gnbreg, intreg and the heckman/etregress helpers each reset the caller's index; all of those resets are gone. The
    .loc accesses stay, because these estimators' build_design returns the frame's own LABELS rather than patsy positions --
    the point round 188 learned by crashing on an .iloc substitution.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = rng.poisson(np.exp(0.5 * x)).astype(float)
    frame = pd.DataFrame(
        {"y": y, "x": x, "z": x * 0.5}, index=[f"o{i}" for i in range(n)]
    )
    frame.loc[["o0"], "y"] = np.nan

    fitted = ws.GeneralizedNegBinRegress.from_formula(
        "y ~ x", frame, lnalpha="z"
    ).fit()

    labels = list(fitted.model_data.index)
    assert int(fitted.nobs) == 99
    assert labels[:3] == ["o1", "o2", "o3"], f"gnbreg lost the labels: {labels[:3]}"
    assert "o0" not in labels


def test_heckman_and_etregress_keep_the_callers_labels() -> None:
    """THE TWO-EQUATION ESTIMATORS, through the shared _select_and_subset helper.

    Both route through helpers that reset the index twice -- once for the subset, once after listwise deletion. MEASURED: on
    a labelled frame heckman reports model_data.index starting ['o0','o1','o2'] and etregress likewise, where both previously
    renumbered from zero.
    """

    rng = np.random.default_rng(11)
    n = 200
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    selected = ((0.5 * x + 0.4 * z + rng.normal(size=n)) > 0).astype(float)
    outcome = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame(
        {
            "y": np.where(selected > 0, outcome, np.nan),
            "y2": 1.0 + 0.5 * x + 0.8 * selected + rng.normal(size=n),
            "x": x,
            "z": z,
            "sel": selected,
            "tr": selected,
        },
        index=[f"o{i}" for i in range(n)],
    )

    heckman = ws.Heckman.from_formula("y ~ x + select(sel ~ z)", frame).fit()
    heckman_labels = list(heckman.model_data.index)
    assert all(str(label).startswith("o") for label in heckman_labels[:5]), (
        f"heckman lost the labels: {heckman_labels[:3]}"
    )
    assert set(heckman_labels).issubset(set(frame.index))

    etregress = ws.EndogenousTreatmentRegress.from_formula(
        "y2 ~ x + treat(tr ~ z)", frame
    ).fit()
    etregress_labels = list(etregress.model_data.index)
    assert all(str(label).startswith("o") for label in etregress_labels[:5]), (
        f"etregress lost the labels: {etregress_labels[:3]}"
    )
    assert set(etregress_labels).issubset(set(frame.index))


def test_nl_keeps_the_callers_labels() -> None:
    """``nl`` (nonlinear.py) is the last estimator changed in this series.

    MEASURED on a 300-row frame labelled o0..o299 with no missing values: nl reports nobs 300 and
    model_data.index ['o0','o1','o2'] where it previously renumbered from zero.

    THE MISSING-VALUE CASE IS A SEPARATE, PRE-EXISTING DEFECT and is NOT asserted here. With any response dropped, nl fails
    with "Residuals are not finite in the initial point" -- and it does so on the stashed tree too, so this series neither
    caused nor fixed it. Recording the distinction matters: a test that lumped the two together would look like a regression
    in the esample work and hide the real bug.
    """

    rng = np.random.default_rng(103)
    n = 300
    x = np.sort(rng.uniform(0.1, 4.0, size=n))
    y = 5.0 * np.exp(-0.8 * x) + rng.normal(scale=0.15, size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"o{i}" for i in range(n)])

    fitted = ws.Nl.from_formula("y = {b0} * exp(-{b1} * x)", frame).fit()

    labels = list(fitted.model_data.index)
    assert int(fitted.nobs) == n
    assert len(labels) == n
    assert labels[:3] == ["o0", "o1", "o2"], f"nl lost the caller's labels: {labels[:3]}"
    assert set(labels) == set(frame.index)


def test_nl_drops_rows_with_missing_responses() -> None:
    """WAS PINNED AS A KNOWN DEFECT; CLOSED BY DROPPING ONLY THE EXPRESSION'S COLUMNS.

    Stata's nl drops the row and reports a smaller e(N). MEASURED on StataNow 19.5 (100 rows, 5 missing
    responses, y = b0*exp(-b1*x)):

        e(N) = 95, e(ll) = 85.5187250038, b0 = 2.01241187, b1 = 0.49734363

    TWO EARLIER ATTEMPTS REVERTED because they dropped rows carrying ANY NaN, which also discarded rows
    whose missing value sat in a WEIGHT column -- legitimate outside the estimation sample -- and broke 23
    weight tests. Dropping only on the response and the columns the expression names leaves those paths
    untouched: the nl and weight suites now run 1594 passing.
    """

    rng = np.random.default_rng(4401)
    n = 100
    x = rng.normal(size=n)
    y = 2.0 * np.exp(-0.5 * x) + rng.normal(scale=0.1, size=n)
    y[[3, 17, 41, 58, 72]] = np.nan
    frame = pd.DataFrame({"y": y, "x": x})

    fitted = ws.Nl.from_formula("y = {b0} * exp(-{b1} * x)", frame).fit()

    assert int(fitted.e["N"]) == 95
    assert float(fitted.e["ll"]) == pytest.approx(85.5187250038, abs=1e-6)
    assert float(fitted.params["/b0"]) == pytest.approx(2.01241187, abs=1e-5)
    assert float(fitted.params["/b1"]) == pytest.approx(0.49734363, abs=1e-5)


def test_estat_summarize_reads_the_sample_from_the_result() -> None:
    """THE PAYOFF OF THE ESAMPLE SERIES: estat summarize now derives its sample from the fitted object.

    MEASURED: a 100-row frame with two missing responses gives N = 98, and estat_summarize(fit) produces output byte-identical
    to estat_summarize(fit, data=fit.model_data). So the summary is reading the estimation sample out of the result rather than
    being told which rows to use -- which is only meaningful because model_data.index now names those rows.

    IF THIS STARTS FAILING because the two outputs diverge, the sample information has stopped travelling with the result.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"o{i}" for i in range(n)])
    frame.loc[["o0", "o1"], "y"] = np.nan

    fitted = ws.Regress.from_formula("y ~ x", frame).fit()

    assert int(fitted.nobs) == 98
    implicit = str(ws.estat_summarize(fitted))
    explicit = str(ws.estat_summarize(fitted, data=fitted.model_data))
    assert implicit == explicit, (
        "estat summarize must derive the sample from the result; a divergence means it fell back to a caller-supplied frame"
    )
    assert "98" in implicit, "the observation count must reflect the estimation sample, not the frame"


def test_predict_covers_the_whole_frame_like_stata() -> None:
    """PREDICT IS NOT SCOPED TO e(sample), AND THAT IS CORRECT -- Stata does the same thing.

    MEASURED on StataNow 19.5 (100 rows, two missing responses, regress y x then predict yhat):
        . list y yhat in 1/3
             y       yhat
        1.   .   1.029083
        2.   .   1.704625
        3.  1.9202402   1.635812
    so yhat is FILLED even where the response is missing -- predict evaluates the fitted equation on every row with usable
    regressors, and e(sample) separately records which rows entered the estimate.

    THIS PACKAGE MATCHES: predict on the full frame returns 100 values whose first three are 1.029083 / 1.704625 / 1.635812,
    identical to Stata's.

    THE TEST EXISTS TO STOP A PLAUSIBLE WRONG "FIX". After the esample series it would be tempting to have predict return only
    the estimation sample, or to write NaN where the response is missing -- both would look tidier and both would disagree with
    Stata. Asserting the full-frame length and the first three values pins the behaviour that was measured.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"o{i}" for i in range(n)])
    frame.loc[["o0", "o1"], "y"] = np.nan

    fitted = ws.Regress.from_formula("y ~ x", frame).fit()
    predicted = np.asarray(fitted.predict(frame), dtype=float)

    assert int(fitted.nobs) == 98, "the ESTIMATE drops the two rows"
    assert len(predicted) == 100, "but PREDICT fills every row, as Stata does"
    assert predicted[0] == pytest.approx(1.029083, abs=1e-6)
    assert predicted[1] == pytest.approx(1.704625, abs=1e-6)
    assert predicted[2] == pytest.approx(1.635812, abs=1e-6)


def test_residuals_line_up_with_the_estimation_frame() -> None:
    """THE WHOLE POINT OF THE SERIES, TESTED END TO END: resid[i] must belong to model_data.index[i].

    MEASURED: a 100-row frame labelled o0..o99 with two missing responses gives nobs 98, len(resid) 98 and len(model_data) 98,
    and resid[0] equals y['o2'] - fittedvalues[0] exactly. Before the esample series that last check was impossible, because
    model_data.index was [0, 1, 2] and 'o2' did not appear anywhere in it.

    THIS IS THE ASSERTION THE EARLIER ROUNDS IMPLIED BUT NEVER MADE. Rounds 183-190 each checked that model_data.index carried
    the caller's labels; this checks that the ARRAY BESIDE IT is indexed the same way. A frame with right labels and
    misaligned residuals would have passed every one of those tests.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x}, index=[f"o{i}" for i in range(n)])
    frame.loc[["o0", "o1"], "y"] = np.nan

    fitted = ws.Regress.from_formula("y ~ x", frame).fit()

    assert int(fitted.nobs) == len(fitted.resid) == len(fitted.model_data) == 98
    first = fitted.model_data.index[0]
    assert first == "o2", "the first retained row is the third of the caller's frame"
    expected = float(frame.loc[first, "y"]) - float(fitted.fittedvalues[0])
    assert float(fitted.resid[0]) == pytest.approx(expected, abs=1e-12)

    # and every residual must satisfy the same relation, not just the first
    for position, label in enumerate(fitted.model_data.index):
        observed = float(frame.loc[label, "y"])
        rebuilt = observed - float(fitted.fittedvalues[position])
        assert float(fitted.resid[position]) == pytest.approx(rebuilt, abs=1e-12), label


def test_discrete_residuals_are_aligned_with_the_estimation_frame() -> None:
    """THE END-TO-END CHECK, EXTENDED TO logit / probit / poisson.

    Round 195 verified this for regress. These three estimators were fixed in round 186 by the same three-part change, and this
    confirms the residual arrays line up the same way.

    MEASURED: a 100-row frame labelled o0..o99 with two missing variables gives nobs 98 for all three, model_data.index[0] is
    'o2', and resid[0] equals the observed response minus fittedvalues[0] in every case.

    A NOTE ON FIXTURE CONSTRUCTION, because my first attempt at this check silently passed for the wrong reason: I built the
    binary response with (y > 1).astype(float) applied to a frame that ALREADY had NaN, which turned the missing values into
    False rather than leaving them missing -- logit then reported nobs 100 and the comparison proved nothing. The response
    columns are now NaN-ed after construction.
    """

    rng = np.random.default_rng(11)
    n = 100
    x = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(0.5 * x)))
    binary = (rng.uniform(size=n) < probability).astype(float)
    counts = rng.poisson(np.exp(0.5 * x)).astype(float)
    frame = pd.DataFrame(
        {"y01": binary, "cnt": counts, "x": x}, index=[f"o{i}" for i in range(n)]
    )
    frame.loc[["o0", "o1"], ["y01", "cnt"]] = np.nan

    for name, lhs in (("Logit", "y01"), ("Probit", "y01"), ("Poisson", "cnt")):
        fitted = getattr(ws, name).from_formula(f"{lhs} ~ x", frame).fit()
        position = 0
        label = fitted.model_data.index[position]
        assert int(fitted.nobs) == 98, name
        assert len(fitted.resid) == len(fitted.model_data) == 98, name
        assert label == "o2", f"{name}: the first retained row must be the third of the caller's frame"
        rebuilt = float(frame.loc[label, lhs]) - float(fitted.fittedvalues[position])
        assert float(fitted.resid[position]) == pytest.approx(rebuilt, abs=1e-9), name
