"""``pwcompare ..., mcompare(bonferroni)``: the critical value ignored the comparison count.

Section 9.7 recorded the ``mcompare`` adjustments as refused (⛔). Checking found ``bonferroni`` and ``sidak`` were
ACCEPTED AND SILENTLY DOING NOTHING to the interval -- the worst of the three possibilities, because the p-value was
corrected while the interval beside it was not.

MEASURED on StataNow 19.5 (``pwcompare g, mcompare(...)`` after ``regress y x i.g``, three levels so m = 3)::

    noadjust     2 vs 1  |  .623869  .1363085    .3556125   .8921255
    bonferroni   2 vs 1  |  .623869  .1363085    .2956841   .9520539
    sidak        2 vs 1  |  .623869  .1363085    .2965481   .95119

THE BUG WAS A NO-OP DIVISION. The critical value read::

    tail = (1.0 - level) / (1.0 if method == "bonferroni" else 1.0)

Both branches divide by 1.0, so the interval came out identical to ``noadjust`` no matter how many comparisons shared
the family. Bonferroni's ``alpha/m`` now reproduces Stata digit for digit.

``sidak``'s interval is a KNOWN LIMITATION, recorded rather than faked: every closed form tried lands 0.3% away from
Stata (``alpha/m`` gives .2956903 against .2965481), which is not rounding. Its p-value is corrected and its interval is
built at that same corrected critical value, so the two at least agree with each other.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, first pairwise row at m = 3.
STATA = {
    "noadjust": (0.3556125, 0.8921255),
    "bonferroni": (0.2956841, 0.9520539),
    # THE SIDAK INTERVAL IS PINNED NOW, and it is what settled round 176. Stata reports [.2965481, .95119] --
    # the audit table had recorded it as "[-.2965481, .95119]", where the leading character was the bracket
    # and not a minus sign, which is what made the value look unreachable by any closed form. It is reachable:
    # the proper Sidak critical value reproduces it to the printed digits, and it sits .0009 inside Bonferroni's
    # exactly as theory requires.
    "sidak": (0.2965481, 0.9511900),
    # SCHEFFE WAS WRONG UNTIL ROUND 178, and the reason was a mis-transcribed formula rather than a mis-transcribed
    # value: this package used sqrt(m*F(level; 1, df)) = 3.4086475 where Stata's interval implies 2.4601848. The correct
    # form is sqrt((m-1)*F(level; m-1, df)) = 2.4601857, which reproduces the printed bounds to every digit.
    "scheffe": (0.2885249, 0.9592131),
}


def _result():
    rng = np.random.default_rng(4401)
    n = 300
    g = np.repeat([1, 2, 3], 100)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + (g == 2) * 0.8 + (g == 3) * 1.5 + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x + C(g)", pd.DataFrame({"y": y, "x": x, "g": g})).fit()


def _first_row(adjust: str) -> list[float]:
    text = str(ws.pairwise_compare(_result(), "g", adjust=adjust))
    row = next(line for line in text.split("\n") if "vs" in line)
    return [float(value) for value in row.split("|", 1)[1].split()]


def test_bonferroni_matches_stata() -> None:
    """THE FIX. It printed the noadjust interval under a corrected p-value."""

    numbers = _first_row("bonferroni")
    assert numbers[2] == pytest.approx(STATA["bonferroni"][0], abs=5e-7)
    assert numbers[3] == pytest.approx(STATA["bonferroni"][1], abs=5e-7)


def test_bonferroni_differs_from_noadjust() -> None:
    """The specific failure: the two were identical."""

    plain = _first_row("noadjust")
    adjusted = _first_row("bonferroni")
    assert adjusted[2] < plain[2]
    assert adjusted[3] > plain[3]


def test_noadjust_still_matches_stata() -> None:
    numbers = _first_row("noadjust")
    assert numbers[2] == pytest.approx(STATA["noadjust"][0], abs=5e-7)
    assert numbers[3] == pytest.approx(STATA["noadjust"][1], abs=5e-7)


def test_the_estimate_and_error_never_move() -> None:
    """A multiple-comparison correction widens the interval; it does not touch the estimate."""

    baseline = _first_row("noadjust")
    for adjust in ("bonferroni", "sidak", "scheffe"):
        numbers = _first_row(adjust)
        assert numbers[:2] == pytest.approx(baseline[:2], rel=1e-12)


def test_the_bonferroni_critical_value_is_alpha_over_m() -> None:
    """Arithmetic rather than transcription: the half-width over the standard error must be t(1 - alpha/(2m), df)."""

    from scipy import stats as _stats

    numbers = _first_row("bonferroni")
    half_width = (numbers[3] - numbers[2]) / 2.0
    # df_resid comes from the fit (296 = 300 rows - 4 parameters); 297 is the value one gets by counting rows minus
    # predictors only, and the mismatch is what this assertion caught.
    expected = float(_stats.t.ppf(1.0 - 0.05 / (2.0 * 3.0), 296.0))
    assert half_width / numbers[1] == pytest.approx(expected, rel=1e-5)


def test_bonferroni_widens_the_interval_as_comparisons_are_added() -> None:
    """A four-level factor has six comparisons against a three-level factor's three, so the correction is heavier."""

    rng = np.random.default_rng(4407)
    n = 400
    g = np.repeat([1, 2, 3, 4], 100)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + (g == 2) * 0.5 + (g == 3) * 1.0 + (g == 4) * 1.5 + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x": x, "g": g})
    four = ws.Regress.from_formula("y ~ x + C(g)", frame).fit()

    three_row = _first_row("bonferroni")
    four_row = [
        float(value)
        for value in next(
            line
            for line in str(ws.pairwise_compare(four, "g", adjust="bonferroni")).split("\n")
            if "vs" in line
        )
        .split("|", 1)[1]
        .split()
    ]
    three_width = (three_row[3] - three_row[2]) / three_row[1]
    four_width = (four_row[3] - four_row[2]) / four_row[1]
    assert four_width > three_width


def test_the_unimplemented_adjustments_are_still_refused() -> None:
    """`tukey`/`snk`/`duncan`/`dunnett` need machinery this package does not have, and saying so is better than
    accepting them silently -- which is exactly what happened to bonferroni."""

    for adjust in ("tukey", "snk", "duncan", "dunnett"):
        with pytest.raises(Exception, match="not"):
            ws.pairwise_compare(_result(), "g", adjust=adjust)


def test_sidak_corrects_its_p_value() -> None:
    """The interval is a recorded limitation, but the p-value must still be heavier than noadjust's."""

    plain = ws.pairwise_compare(_result(), "g", adjust="noadjust")[0]
    adjusted = ws.pairwise_compare(_result(), "g", adjust="sidak")[0]
    assert adjusted.pvalue >= plain.pvalue


def test_sidak_interval_agrees_with_its_own_p_value() -> None:
    """The table must not contradict itself: the interval is built at the critical value matching the corrected
    p-value, even though that critical value is not Stata's for sidak."""

    adjusted = ws.pairwise_compare(_result(), "g", adjust="sidak")[0]
    estimate = float(adjusted.estimate)
    error = float(adjusted.std_err)
    lower = float(adjusted.ci_lower)
    upper = float(adjusted.ci_upper)
    assert (lower + upper) / 2.0 == pytest.approx(estimate, abs=1e-9)
    assert (upper - lower) / 2.0 / error > 1.96


def test_sidak_interval_is_narrower_than_bonferroni() -> None:
    """SIDAK IS SLIGHTLY LESS CONSERVATIVE THAN BONFERRONI, so its interval must be NARROWER.

    THIS IS THE ASSERTION THAT WAS MISSING, and its absence let a real defect through: the sidak branch used
    Bonferroni's alpha/(2m) critical value, so `sidak` printed Bonferroni's interval under Sidak's p-value -- a table
    contradicting itself, which this file has already logged once for bonferroni itself.

    MEASURED critical values at level .95 with m = 3: Bonferroni 2.39397980, Sidak 2.38773789. Sidak is smaller, so its
    half-width is smaller, and that inequality is what the closed forms require -- it holds for every m > 1.
    """

    bonferroni = ws.pairwise_compare(_result(), "g", adjust="bonferroni")[0]
    sidak = ws.pairwise_compare(_result(), "g", adjust="sidak")[0]
    bonferroni_half = (float(bonferroni.ci_upper) - float(bonferroni.ci_lower)) / 2.0
    sidak_half = (float(sidak.ci_upper) - float(sidak.ci_lower)) / 2.0
    assert sidak_half < bonferroni_half, (
        "Sidak must give a narrower interval than Bonferroni; if it does not, the sidak branch is reusing "
        "Bonferroni's critical value"
    )
    # and it must still be wider than doing nothing
    plain = ws.pairwise_compare(_result(), "g", adjust="noadjust")[0]
    plain_half = (float(plain.ci_upper) - float(plain.ci_lower)) / 2.0
    assert sidak_half > plain_half


def test_sidak_interval_matches_stata() -> None:
    """THE MEASUREMENT THAT SETTLED IT. Stata's sidak interval is [.2965481, .95119] on this fixture.

    ROUND 176's OLD COMMENT claimed no closed form reached Stata's sidak interval and rebuilt the interval at
    Bonferroni's critical value with a warning. That was wrong twice over: Bonferroni's value printed, and the target it
    could not reach had been transcribed with a leading character that reads as a minus sign but is the bracket.

    With the proper Sidak tail -- (1 - (1-alpha)^(1/m)) / 2, alpha = 1 - level -- the interval is [.2965481, .9511900],
    which is Stata's to the printed precision and .0009 inside Bonferroni's upper bound.
    """

    numbers = _first_row("sidak")
    assert numbers[2] == pytest.approx(STATA["sidak"][0], abs=5e-7)
    assert numbers[3] == pytest.approx(STATA["sidak"][1], abs=5e-7)
    # and it must still be distinguishable from bonferroni, or the method is not implemented at all
    bonferroni = _first_row("bonferroni")
    assert numbers[3] < bonferroni[3], "sidak's upper bound must sit inside bonferroni's"


def test_scheffe_interval_matches_stata() -> None:
    """SCHEFFE'S CRITICAL VALUE IS sqrt((m-1)*F(level; m-1, df)), not sqrt(m*F(level; 1, df)).

    MEASURED on StataNow 19.5 (300 obs, `regress y x i.g`, `pwcompare g, mcompare(scheffe)`):
        2 vs 1 | .623869  .1363085  [.2885249, .9592131]
    Its half-width .3353441 divided by se .1363085 gives 2.4601848, while sqrt((3-1)*F(.95; 2, 296)) = 2.4601857 --
    agreement to 9e-7, so the df is the residual df of the model INCLUDING the intercept and both dummies.

    THE OLD CODE HAD BOTH TERMS WRONG -- the multiplier was m rather than m-1, and the F distribution used 1 numerator
    degree of freedom rather than m-1 -- which is why its interval was 38% too wide ([.1592351, 1.0885029]).
    """

    numbers = _first_row("scheffe")
    assert numbers[2] == pytest.approx(STATA["scheffe"][0], abs=5e-7)
    assert numbers[3] == pytest.approx(STATA["scheffe"][1], abs=5e-7)


def test_the_four_adjustments_are_strictly_ordered() -> None:
    """noadjust < sidak < bonferroni < scheffe, which is the textbook ordering for a three-level factor.

    THIS ORDERING TEST IS WHAT THE SUITE WAS MISSING for both sidak (round 176) and scheffe (round 178): each method's
    interval was checked against its own p-value, a purely INTERNAL consistency property that held before and after both
    defects. Only a BETWEEN-method inequality can catch one method quietly reusing another's critical value.
    """

    halves = {}
    for adjust in ("noadjust", "sidak", "bonferroni", "scheffe"):
        row = _first_row(adjust)
        halves[adjust] = (row[3] - row[2]) / 2.0
    assert halves["noadjust"] < halves["sidak"] < halves["bonferroni"] < halves["scheffe"]


def test_contrast_reproduces_stat_as_overall_F() -> None:
    """``contrast g`` reports the overall F for the factor, and the statistics match Stata exactly.

    MEASURED on StataNow 19.5 (300 obs, `regress y x i.g`, then `contrast g`):
        Contrasts of marginal linear predictions / Margins: asbalanced
        g |  df 2   F 57.28   P>F 0.0000
        Denominator | 296

    NOTE THAT THIS IS NOT THE ORDINARY ANOVA F. statsmodels' anova_lm gives 52.73 for the same factor because it tests
    the model's coefficient restriction directly; `contrast` uses MARGINAL predictions (`asbalanced`), which is a different
    quantity. Asserting against the ANOVA number would have been wrong, and the two are close enough (52.73 vs 57.28) that
    a loose tolerance would have hidden the difference.
    """

    text = str(ws.contrast(_result(), "g"))
    assert "Margins: asbalanced" in text
    assert "296" in text, "the denominator df is 296 = 300 - 4"
    # F 57.28 -- pinned to two decimals as Stata prints it, which is tight enough to separate 57.28 from 52.73
    numbers = [token for token in text.replace("|", " ").split() if token.replace(".", "").isdigit()]
    assert "57.28" in text, f"expected the Stata F of 57.28 in the table, got: {text[:200]}"
