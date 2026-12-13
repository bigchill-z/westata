# westata — a guide

`westata` reimplements a set of Stata estimation commands in Python, with a statsmodels-style API, and
checks each one against a real Stata installation. It answers one question: *if I run this in Python,
do I get the numbers Stata would print?*

The answer is measured, not asserted. Every comparison in this guide comes from running the **same
data array** through both programs and taking the maximum relative difference over coefficients and
standard errors, at full double precision — not from comparing printed output.

## What you get

- **statsmodels-shaped API.** `Model.from_formula(...).fit()` returns an object with `params`, `bse`,
  `pvalues`, `conf_int()`, `cov_params()`, `summary()`. Existing downstream code keeps working.
- **Stata numerics.** Small-sample corrections, weight semantics, factor-variable coding, degrees of
  freedom, and degrees-of-freedom splits follow the corresponding Stata manual entry.
- **An evidence grade per command**, stored in `tests/conformance/registry.yml`: **E3** means full
  precision `e(b)`/`e(V)` agreement on every invocation an independent sweep exercised; **E2** means a
  real but bounded difference; **E1** means it deviates somewhere, or is not covered.
- **A reproducible check.** `retest/` re-runs the comparison against live Stata; `tests/` replays the
  committed captures without needing a licence.
- **Complete docstrings.** Every public function and class has a NumPy-style docstring with the full
  parameter list, Returns/Attributes, pseudocode examples, an explicit Stata-command correspondence,
  and `Enum source:` markers for enum parameters. The contract lives in
  [`DOCSTRING_SPEC.md`](DOCSTRING_SPEC.md) and is enforced by `python scripts/check_docstrings.py --check`.

Current counts: **54 E3, 26 E2, 15 E1** across 95
registry entries. The E1 entries are listed with their measured numbers in
[Known deviations](#known-deviations).

## Install

`westata` is on PyPI:

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install westata
```

On Linux or macOS use `./.venv/bin/python` instead.

Python 3.10 or newer. `numpy`, `pandas`, `scipy`, `statsmodels`, `patsy`, `pyfixest`, `linearmodels`
and `pyyaml` install automatically — the package does not import without the last three.

`arch` is optional, needed only for GARCH and the Phillips–Perron test:

```bash
.venv/Scripts/python.exe -m pip install "westata[arch]"
```

To modify the library itself, clone it and install in editable mode with the test extra; the suite
then runs without a Stata licence, replaying the committed captures:

```bash
git clone https://github.com/bigchill-z/westata.git
cd westata
.venv/Scripts/python.exe -m pip install -e ".[test]"
.venv/Scripts/python.exe -m pytest -q
```

## The shape of the API

```python
import pandas as pd
import westata as ws

df = pd.read_csv("docs/data/auto.csv")

res = ws.Regress.from_formula("price ~ weight + mpg + C(foreign)", df).fit()
print(res.summary(style="stata"))
print(res.params["weight"])
print(res.bse["weight"])
print(res.conf_int().loc["weight"])
```

Every estimator follows the same three steps: `from_formula(...)` builds the model, `.fit()` estimates
it, and the result carries the usual accessors. Options that Stata exposes as command syntax become
keyword arguments:

```python
# Stata:  regress price weight mpg, vce(robust)
ws.Regress.from_formula("price ~ weight + mpg", df).fit(cov_type="HC1")

# Stata:  regress price weight mpg, vce(cluster foreign)
ws.Regress.from_formula("price ~ weight + mpg", df).fit(
    cov_type="cluster", cov_kwds={"groups": df["foreign"]},
)

# Stata:  regress price weight mpg [aweight=w]
# weights and weight_type are from_formula arguments, not fit ones.
weighted = df.assign(w=np.abs(np.random.default_rng(0).normal(size=len(df))))
ws.Regress.from_formula(
    "price ~ weight + mpg", weighted, weights=weighted["w"], weight_type="aweight",
).fit()
```

## Commands by family

### Linear regression and instrumental variables

| Stata | westata |
|---|---|
| `regress` | `Regress`, `WLS` via `weights=` |
| `ivregress 2sls` / `liml` / `gmm` | `IV2SLS`, `IVLIML`, `IVGMM` |
| `eivreg` | `ErrorsInVariablesRegress` |
| `reghdfe` | `RegressHighDimFixedEffects` (backend: `pyfixest`) |
| `areg` | `Areg` (its own command; `absorb=` required, reports `_cons`) |
| `nl` | `Nl` |

```python
ws.IV2SLS.from_formula("y_iv ~ w + [x_endog ~ z1 + z2]", sim).fit()
ws.RegressHighDimFixedEffects.from_formula("y ~ x1 + x2 | firm + year", panel).fit()
```

**Where `xtreg, re`'s `e(rmse)` comes from**

Two different scalars: `e(rmse)` and `e(sigma_e)`. Neither is the random-effects model's own
residual rmse:

| scalar | source |
|---|---|
| `e(sigma_e)` | the WITHIN regression's rmse, `sqrt(sse/df_t)` (`xtreg_re.ado:128`) |
| `e(rmse)` | a second `_regress` on quasi-demeaned data over the full design, `xtreg_re.ado:298` |

The second fit demeans every right-hand variable by `x - theta·mean_i(x)`, keeps the **year dummies**,
appends `cons = 1 - theta`, and runs under `hascons`. Dropping the year dummies from that demeaned
regression gives `10096.69` instead of `9570.04` — the trap that made this value wrong for five
releases in westata. On `y ~ k1 + C(year)` the two now agree to the last digit:

```python
pdata = df.head(72).copy()
pdata["firm"] = (pdata.index // 6) + 1
pdata["year"] = (pdata.index % 6) + 1
fit = ws.PanelRegressRE.from_formula("price ~ mpg + weight", pdata, entity="firm", time="year").fit()
print(fit.e["rmse"], fit.e["sigma_e"])
```


**Describing a panel: `panel_set`, `panel_describe` and `panel_summarize`**

`panel_set` validates that the entity/time pair identifies the observations and reports the shape Stata
prints, including whether the panel is strongly balanced and whether any entity skips a period:

```python
ws.panel_set(pdata, entity="firm", time="year")
# Panel variable: pid (strongly balanced)
#  Time variable: year, 1970 to 1986
#          Delta: 1 unit
```

`panel_describe` adds the resource: the entity and time ranges with `n`/`T`, the `Delta` and `Span`, the
distribution of the per-entity counts, and the observation-pattern table where `1` means the period
is present and `.` means it is missing:

```python
ws.panel_describe(pdata, entity="firm", time="year")
```

`panel_summarize` splits each variable into its overall, between and within components. Three details are easy
to get wrong and were measured rather than assumed:

* the within standard deviation is the plain sample sd of the deviations (`ddof=1`); multiplying by
  `sqrt(T/(T-1))` -- the rescaling used elsewhere -- gives a different number;
* the within min/max are the deviations shifted back by the **grand** mean, not the raw deviations;
* the row label is left-aligned in 8 columns, so `within` carries two trailing spaces and `between`
  one.

```python
ws.panel_summarize(pdata, ["price", "mpg"], entity="firm", time="year")
```

All three raise `ConsistencyError` when a column is absent or when the pair does not identify the
observations, rather than silently estimating on duplicates.

### Panel data

| Stata | westata |
|---|---|
| `xtreg, fe` / `re` / `be` / `fd` | `PanelRegressFE`, `PanelRegressRE`, `PanelRegressBE`, `PanelRegressFD` |
| `xtlogit, fe` / `re` / `pa` | `PanelLogit(method=...)` |
| `xtpoisson` | `PanelPoisson` |
| `xtnbreg` | `PanelNbRegress` |
| `xttobit` | `PanelTobit` |
| `xtgls` | `PanelGls` |
| `xtpcse` | `PanelPcse` |
| `xtabond` | `PanelAbond` |
| `xtivreg` | `PanelIVRegress` |

```python
ws.PanelRegressFE.from_formula("y ~ x1 + x2", panel, entity="firm", time="year").fit()
ws.PanelLogit.from_formula("binary ~ x1 + x2", panel, entity="firm", time="year",
                        method="fe").fit()
```

### Discrete choice and counts

| Stata | westata |
|---|---|
| `logit` / `probit` | `Logit`, `Probit` |
| `ologit` / `oprobit` | `OrderedLogit`, `OrderedProbit` |
| `poisson` | `Poisson` |
| `nbreg` / `nbreg, dispersion(constant)` | `NegativeBinomial`, `NegativeBinomialNB1` |
| `ztp` / `ztnb` | `ZeroInflatedPoisson`, `ZeroInflatedNegativeBinomial` |
| `tnbreg` | `TruncatedNegativeBinomial` |

**Odds ratios: `logit ..., or`**

Stata's `or` reports exponentiated coefficients. In westata that is the `odds_ratio` keyword on
`summary`:

```python
print(ws.Logit.from_formula("foreign ~ mpg + weight", df).fit().summary(odds_ratio=True))
```

The option changes five things and **not** the inference:

| item | without `or` | with `or` |
|---|---|---|
| column header | `Coefficient` | `Odds ratio` |
| estimate | `b` | `exp(b)` |
| standard error | `se(b)` | `exp(b) * se(b)` |
| confidence interval | `[b ± z·se]` | exponentiated endpoints |
| footer | — | `Note: _cons estimates baseline odds.` |

`z` and `P>|z|` are **identical** either way: they come from the untransformed scale, so `or` is a
presentation change, not a re-test.

The raw values are also available as a property — note it is **not callable**:

```python
fitted = ws.Logit.from_formula("foreign ~ mpg + weight", df).fit()
fitted.odds_ratios          # pd.Series, no parentheses
```

### Limited dependent variables

| Stata | westata |
|---|---|
| `tobit` | `Tobit` |
| `truncreg` | `TruncatedRegress` |
| `intreg` | `IntervalRegress` |
| `heckman` | `Heckman(method="twostep" or "ml")` |
| `etregress` | `EndogenousTreatmentRegress(method="control" or "ml")` |

```python
ws.Tobit.from_formula("rep78 ~ weight + length", df, lower=0).fit()
ws.Heckman.from_formula("y_sel ~ w + select(observed ~ z1 + z2)", sim).fit(method="ml")
```

**`panel_test0` — the Breusch-Pagan LM test for random effects**

After a random-effects fit, `ws.panel_test0(result)` reproduces Stata's `panel_test0`:

```python
# 12 entities x 6 periods: panel_test0 requires a balanced panel.
panel = df.head(72).copy()
panel["sid"] = (panel.index // 6) + 1
panel["year"] = (panel.index % 6) + 1
re_fit = ws.PanelRegressRE.from_formula(
    "price ~ mpg + weight", panel, entity="sid", time="year"
).fit()
print(ws.panel_test0(re_fit))
```

The panel variable is taken from the fit's own `e(ivar)`, so no `entity=` argument is needed; pass
one only to override. The output names that variable in its equation line, as Stata does.

Only the **balanced** panel form is implemented. An unbalanced panel raises rather than reporting a
statistic that would differ from Stata's by a few percent.

**`xtreg ..., re theta` — report the quasi-demeaning factor**

Stata's `theta` is a REPORTING option, not an estimation one: it changes what is printed, not what is
estimated. In westata it is the `theta` keyword on `summary`:

```python
re_fit = ws.PanelRegressRE.from_formula(
    "price ~ mpg + weight", panel, entity="sid", time="year"
).fit()
print(re_fit.summary(theta=True))
```

A balanced panel prints one line between the fit block and the coefficient table, exactly as Stata
does:

```
theta        = .81012778
```

An unbalanced panel prints the five percentiles of the per-entity theta in a ruled box, because theta
then depends on each entity's own group size and there is no single value to report:

```
------------------- theta --------------------
  min      5%       median        95%      max
0.8150   0.8204     0.8204     0.8204   0.8204
```

The underlying scalars are always available without the flag, as `e(theta)` or the five `e(thta_*)`
keys (the two forms are mutually exclusive). The flag is a **no-op** on `xtreg, fe` / `be` / `mle`,
where Stata answers `option theta not allowed` (r(198)), and under `style='statsmodels'`.

**`panel_overid` — the Sargan-Hansen test of overidentifying restrictions**

Stata's `panel_overid` is a user-written command (Schaffer & Stillman), not a base one. After a
random-effects fit it asks whether the extra moment conditions that the RE estimator uses hold; a
rejection means RE is inconsistent and fixed effects is preferred.

```python
re_fit = ws.PanelRegressRE.from_formula(
    "price ~ mpg + weight", panel, entity="sid", time="year"
).fit()
print(ws.panel_overid(re_fit))
```

```
Test of overidentifying restrictions: fixed vs random effects
Cross-section time-series model: xtreg re
Sargan-Hansen statistic  53.285  Chi-sq(7)    P-value = 0.0000
```

`r(j)`, `r(jdf)` and `r(jp)` are `result.statistic`, `result.df` and `result.pvalue`, and
The `to_dict()` method names them the way Stata does. Two things are load-bearing and both are measured:

- the **VCE follows the original fit**. The same equation gives `53.285` under the conventional
  VCE and `221.225` under `cov_type="robust"` — a 4x difference, not a rounding one. `panel_overid.ado`
  mirrors `e(vcetype)` when it refits, and so does this implementation.
- the auxiliary equation is quasi-demeaned at the **original `e(theta)`**. Every added regressor is
  a within deviation with a zero group mean, so it carries no between variation; re-estimating the
  variance components instead drifts `sigma_u` from `.1332` to `.0947` and lands 4.66 away on the
  statistic. Stata's own `panel_overid, noisily` prints the original `sigma_u`/`theta`, which is what
  the fixed-theta solve reproduces.

Only the `xtreg, re` branch is implemented: `xtreg, fe` is refused by the ado itself, and the
`xtivreg`/`xtivreg2`/`xthtaylor` branches need `ivreg2` plus an instrument set this package does not
record, so they raise rather than approximate. Unbalanced panels are refused too — they store no
single `e(theta)`, only the five percentiles, and choosing one would be inventing an estimator.

**The variance-component block of xtreg, mle**

`PanelRegressMLE` reproduces Stata's `xtreg ..., mle`. Below the coefficient table it prints
`/sigma_u`, `/sigma_e` and `rho`, each with a confidence interval:

```python
panel = df.head(72).copy()
panel["sid"] = (panel.index // 6) + 1
panel["year"] = (panel.index % 6) + 1
res = ws.PanelRegressMLE.from_formula("price ~ mpg + weight", panel,
                                       entity="sid", time="year").fit()
print(res.summary())
```

The two sigmas take their interval on the log scale; `rho` takes it on the **probit** scale, because
Stata builds it as `diparm sigma_u sigma_e, ci(probit)`. That interval is deliberately asymmetric —
on the reference data it sits 2.23 standard errors below the estimate and 1.67 above — so a symmetric
`rho ± z·se` is wrong even though it looks plausible.

### Which `cov_type` matches Stata's `, r`

The robust VCE scale factor **differs by command**, and the letter `r` does not identify it:

| Stata | westata |
|---|---|
| `regress ..., r` | `cov_type="HC1"` |
| `ivregress ..., r` | `cov_type="HC0"` |
| `logit ... , r` / `probit ..., r` | `cov_type="robust"` |

For an ML command, `robust` applies `N/(N-1)` — which is what Stata does — while `HC1` applies
statsmodels' `N/(N-K)` and inflates every standard error. On titanic with `[fweight=freq]`:

| call | `se[child]` |
|---|---|
| Stata `logit ..., r` | `0.2767452` |
| `cov_type="HC1"` | `0.2770602` |
| `cov_type="robust"` | `0.2767452` |

```python
# auto.csv carries `foreign` as an indicator, so this is a runnable ML example.
print(ws.Logit.from_formula("foreign ~ mpg + weight", df).fit(cov_type="robust").summary())
```

To choose rather than guess, compute `Stata_se / HC0_se` and square it: `N/(N-K)` means `HC1`,
`N/(N-1)` means `robust`, `1` means `HC0`.

A robust ML fit also **renames the log-likelihood**: Stata prints `Log pseudolikelihood`, because the
standard errors come from a quasi-ML sandwich rather than the information matrix.

### Quantile and robust regression

| Stata | westata |
|---|---|
| `qreg` | `QuantileRegress` |
| `sqreg` | `SimultaneousQuantileRegress` |
| `bsqreg` | `BootstrappedQuantileRegress` |
| `rreg` | `RobustRegress` |

### Systems of equations

| Stata | westata |
|---|---|
| `sureg` | `SeeminglyUnrelatedRegress` |
| `mvreg` | `MultivariateRegress` |
| `manova` | `Manova` |

```python
ws.SeeminglyUnrelatedRegress.from_formula(["price ~ weight + mpg", "mpg ~ weight + foreign"], df).fit()
ws.SeeminglyUnrelatedRegress.from_formula(["price ~ weight + mpg", "mpg ~ weight + foreign"], df
                     ).fit(cov_type="robust")
```

### Causal inference

| Stata | westata |
|---|---|
| `teffects nnmatch` / `ra` / `ipw` / `aipw` | `NearestNeighbourMatching`, `RegressionAdjustment`, `IPW`, `AIPW` |
| `teffects nnmatch ..., atet` / `caliper()` | `treatment_effects_nnmatch(...)` — the function form adds `caliper` and `tie_tolerance` |
| `teffects psmatch ..., atet` | `treatment_effects_psmatch(...)` |
| `tebalance summarize` | `treatment_balance_summarize(...)` |
| `didregress` / `xtdidregress` | `DIDRegress`, `PanelDIDRegress` |
| `rcm` | `rcm(...)` — pass `selected=` for a result that matches Stata |
| `synth` (default path) | `synth(...)` — six `e()` matrices, evidence grade E2 |

Both matching estimators use Stata's tie rule: every control at the k-th smallest
distance counts as a match, not just the first. That rule is what the numbers hinge
on — on the reference data 47 of 185 treated units have ties. The *standard errors*
are not reproduced (the AI-robust and sandwich forms live in compiled code), so
`se`/`z`/`p`/`ci` come back `NaN` rather than as a plausible guess.

```python
d = df.dropna(subset=["price", "mpg", "weight"]).copy()
d["treat"] = (d["foreign"] > 0).astype(int)
ws.treatment_effects_nnmatch(d["price"], d["treat"], d[["mpg", "weight"]], nneighbor=2)
ws.treatment_balance_summarize(d["treat"], d[["mpg", "weight"]], names=["mpg", "weight"])
```

### Time series

| Stata | westata |
|---|---|
| `arima` | `ARIMA` |
| `arch` / `garch` | `GARCH` (needs `arch`) |
| unit-root tests | `unitroot(test=...)`, `PanelUnitroot` |
| `vec_rank` | `vec_rank(...)` — `lags(1)` included |
| `var_select_order` / `var_lmar` / `var_stable` / `var_wle` | `var_select_order`, `var_lmar`, `var_stable`, `var_wle` (and `var_stable(...).plot()` for `var_stable, graph`) |
| `vec_lmar` / `vec_stable` | `vec_lmar`, `vec_stable` |
| `var_granger` | `var_granger(fitted)` |
| `prais` | `Prais.from_formula(formula, data)` / `prais(frame, formula)` |
| `newey_west` | `Newey.from_formula(formula, data, lag=...)` / `newey_west(formula, data, lag=...)` |
| `synth` | `Synth.from_variables(data, unit=..., time=..., depvar=..., predictors=[...], trunit=..., trperiod=...)` |
| `synth2` | `Synth2.from_variables(...)`, same options |
| `rcm` | `RegressionControlMethod.from_variables(outcome, data, predictors=[...], unit=..., time=..., treated_unit=..., treatment_period=...)` |
| `rd_robust` | `RDRobust.from_variables(outcome, running, data, *, bandwidth=...)` |
| `teffects ra` | `TreatmentEffectsRa.from_variables(outcome, treatment, data, covariates=[...])` |
| `teffects psmatch` | `TreatmentEffectsPsmatch.from_variables(...)` |
| `teffects nnmatch` | `TreatmentEffectsNnmatch.from_variables(...)` |

```python
values = df.dropna(subset=["price", "mpg"])[["price", "mpg"]].to_numpy(dtype=float)
ws.var_granger(ws.VAR(values, lags=1, names=["price", "mpg"]).fit())
ws.vec_rank(values, lags=1)
```

**`varbasic` and `irf table`**

`varbasic` fits a VAR and registers an impulse-response function. Two things about it surprise
people coming from `var`:

* **`varbasic ..., irf` prints only the estimation block.** The responses are registered but not
  shown; `irf_table` is the second command that reveals them, which is exactly Stata's split between
  `varbasic` and `irf table irf`.
* **`lags(p)` keeps only lag `p`**, not the range `1..p`. `lags(2)` therefore has two coefficients
  (`L2` and the constant), and its response is exactly zero on every step that is not a multiple of
  two.

```python
vdata = df.head(40).copy()
vdata["t"] = range(1, 41)
vdata["dlny"] = np.log(vdata["price"]).diff()
fit = ws.varbasic(vdata, "dlny", lags=1, time="t")
print(fit)                 # the estimation block
print(ws.irf_table(fit))   # the responses
```

Filtering is pandas' job: slice the frame and pass it in. `subset` follows the package rule (R3.4) —
it is applied as `data.loc[subset]` **before** anything is estimated, so it always agrees with
pre-filtering the frame.

One consequence worth knowing: Stata builds the lag over the complete time axis (`_qsur.ado:54`), so a
condition that cuts the **head** of the series keeps one more observation there than it does here.
This package deliberately does not reproduce that — the sample is whatever pandas hands over:

| `if year>=1985` | N | response at step 1 |
|---|---|---|
| Stata | 29 | `.528017` |
| westata, sliced or `subset=` | 28 | `.502390` |

Cutting the tail (`year<2013`) matches Stata either way.

**`time=` is optional, but it is doing real work.** Omitting it changes no number — every
coefficient, criterion and IRF is identical — and only the `Sample:` line degrades to
`(not recorded)`. What it buys you is the **time axis**, which decides whether a lag is even defined:

* The lag is taken on the axis, not on row position. With an interior gap, a row whose predecessor
  period is missing cannot enter the sample, and Stata says so on the header line:

  | `gdp_china.dta` with `year == 1989` dropped | Sample line | N |
  |---|---|---|
  | Stata | `Sample: 1980 thru 2013, but with a gap` | 32 |
  | westata with `time=` | same, byte for byte | 32 |
  | westata without `time=` | `Sample: (not recorded)`, lag shifted by row | 33 |

  The 33rd row is not a spare observation: it pairs 1990 with 1988 — a different year — and moves
  `L1` off Stata's `.5016988`. Pass `time=` whenever the frame can have a hole; without it, that
  alignment is the caller's responsibility.

* It also turns three silent failures into refusals, matching `tsset`: a `time` naming a column that
  does not exist, a time column containing missing values, and duplicate periods.

The bands are delta-method bands with Stata's `/T` covariance normalisation, and the numbers use
Stata's `%10.0g` format — below `1e-5` they switch to scientific notation.


**Plotting the responses: `irf_table(...).plot()`**

`varbasic` registers the impulse responses; `irf_table` tabulates them; `plot()` draws them. One panel
per (impulse, response) pair, with the delta-method band filled behind the path.

```python
fit = ws.varbasic(vdata, "dlny", lags=1, time="t")
ws.irf_table(fit).plot()                    # one pair
ws.irf_table(fit, all=True).plot()          # every combination, one panel each
```

`matplotlib` is imported inside the method, so it is not required unless you plot. Install it with
`pip install "westata[plot]"`; without it the call raises an `ImportError` naming that extra.

Useful arguments: `ax=` to draw into an axis you already own, `show_ci=False` for the path alone,
`markers=True`, `grid=False`, and `figsize=(w, h)`. Every other keyword goes to `Axes.plot`.

**Plotting stability: `var_stable(...).plot()`**

`var_stable, graph` draws the eigenvalues of the COMPANION matrix in the complex plane — real part on
x, imaginary part on y — with the unit circle behind them. `var_stable(...).plot()` is that figure.

```python
# `df` here is the guide's auto.csv; any two series work.
fit = ws.VAR(df[["price", "mpg"]], lags=2).fit()
ws.var_stable(fit).plot()                       # circle + points
ws.var_stable(fit).plot(labels=True)            # annotate with the modulus
ws.var_stable(fit).plot(labels="distance")      # Stata's `dlabel`: 1 - |eigenvalue|
```

| | |
|---|---|
| points | one per companion-matrix root, so a bivariate VAR(2) has **four** |
| stability | a point **inside** the circle is stable; on or outside it is not |
| labels | `True` = modulus (`modlabel`), `"distance"` = `1 - modulus` (`dlabel`), or a format string |
| other | `ax=`, `figsize=`, `title=`, `grid=`, `unit_circle=False`; extra keywords go to `Axes.scatter` |

Labels are placed radially and stacked vertically when two roots nearly coincide — the reference fit
has real roots `.82182` and `.7970223` only `0.025` apart, which a naive offset prints on top of each
other. As with `irf_table().plot()`, `matplotlib` is optional and imported inside the method.

**`var`'s `Sample:` line on a date axis**

`var` prints the actual `tsset` periods, and a `datetime64` column is labelled the way Stata's
`%t?` formats print them:

| axis spacing | label |
|---|---|
| yearly | `1981` |
| quarterly | `1990q2` |
| monthly | `1990m2` |
| weekly | `1990w2` |
| half-yearly | `1990h2` |
| daily | `02jan1990` |

The frequency is inferred from the smallest step on the axis, because pandas stores no Stata
format to read; an axis whose spacing matches nothing falls back to the calendar date, the only
label that is true whatever the spacing. A numeric axis keeps its number (`1981`, and `1981.5`
stays fractional).

```python
# `df` is this guide's auto.csv; any two series plus a date axis work.
# DELIBERATELY SEPARATE NAMES: this block must not touch `vdata`/`fit`, which later blocks in
# this guide build on and then reuse.
label_demo = df.dropna(subset=["price", "mpg"]).copy()
label_demo["quarter"] = pd.date_range("1961-04-01", periods=len(label_demo), freq="QS")
label_fit = ws.VAR(label_demo[["price", "mpg"]], lags=1, time=label_demo["quarter"]).fit()
# Sample: 1961q2 thru ...             Number of obs = ...
```

Without `time=` the row index is printed instead — an honest fallback rather than invented dates.

**Plotting impulse responses: `irf_graph()`**

Stata's `irf graph oirf` is a subcommand plus a statistic. `ws.irf_graph(fit, statistic=...)`
draws the same thing: one subgraph per (impulse, response) combination, with the confidence band.

```python
fit = ws.VAR(df[["price", "mpg"]], lags=2).fit()
ws.irf_graph(fit, statistic="oirf")                      # all four pairs
ws.irf_graph(fit, statistic="oirf", periods=12)          # longer horizon
ws.irf_graph(fit, statistic="oirf", impulse="mpg", response="price")   # one panel
ws.irf_graph(fit, statistic="fevd")                      # variance decomposition
```

After a `var`, **five** statistics are defined — `irf`, `oirf`, `cirf`, `coirf`, `fevd`. Stata's
syntax also accepts `dm`, `cdm`, `sirf`, `csirf` and `sfevd`, but prints `.` in every cell for
them after `var` (they belong to the ARDL/ECM family and to `svar`). This package refuses them and
says which model they belong to, rather than plotting zeros.

| | |
|---|---|
| `impulse=`, `response=` | Stata's `impulse()` / `response()`; narrows the panels |
| `show_ci=False` | Stata's `noci` |
| `level=0.99` | Stata's `level(99)` |
| `individual=True` | one figure per combination instead of one figure of subgraphs |
| `same_y=True` | share one y-axis across panels — off by default, as in Stata |
| `periods=` | last step, inclusive |
| `lstep=`, `ustep=` | Stata's `lstep()` / `ustep()`: trim the reported step range |

`ws.irf_series(fit, statistic=...)` returns the same numbers without drawing them, shaped
`(step, response, impulse)` for every statistic — so one index convention covers all five.

Two measured traps are worth knowing because both look plausible when wrong. `coirf` is the
cumulative sum of the **orthogonalised** responses; statsmodels' own `orth_cum_effects` is a
different series (`.008323` against Stata's `.008195` at step 4). And `fevd` comes from a
`(response, step, impulse)` array that starts at step 1, so Stata's all-zero step 0 is prepended;
a wrong axis permutation swaps `.121271` with `.002094`.


**Comparing shapes: `irf_ograph()`**

`irf graph` gives every combination its own subgraph. `irf ograph` puts several on **one** axis so
the shapes are directly comparable:

```python
ws.irf_ograph(fit, impulse="mpg", response="price", statistic=["oirf", "coirf"])
ws.irf_ograph(fit, ographs=[("price", "price", "oirf"), ("mpg", "mpg", "oirf")])
```

The second form is Stata's own `(impulse response statistic)` spec list. The confidence band is
drawn only when a single spec is overlaid — several overlapping bands on one axis are unreadable.

**The third variant, `irf_cgraph()`.** The three commands differ only in how panels are arranged,
which is exactly what makes them easy to mix up:

| command | a "spec" becomes | figure |
|---|---|---|
| `irf_graph()` | one panel | all combinations side by side |
| `irf_ograph()` | one line | several series overlaid on one axis |
| `irf_cgraph()` | one panel | several specs combined as subgraphs |

```python
ws.irf_cgraph(fit, specs=[("price", "mpg", "oirf"), ("price", "mpg", "fevd")])
ws.irf_cgraph(fit, specs=[("price", "price", ["oirf", "cirf"])])   # one panel, two series
```

A spec may carry several statistics, which then share that panel with a legend.

**Saving figures.** Every drawing call takes `save=` (Stata's `isaving()`). With `individual=True`
the panels get numbered files (`panel1.png`, `panel2.png`, …), which is what `iname(stub)` does —
writing them all to one path would leave only the last one on disk.


**Regression diagnostic plots: `rvf_table(res).plot()` and the rest**

Stata ships seven plotting commands for `regress` postestimation. Each is available here as a
`*_table(result)` builder whose `.plot()` draws it, so the numbers stay inspectable via `.to_frame()`
and the drawing stays optional:

```python
fit = ws.Regress.from_formula("price ~ mpg + weight", vdata).fit()
ws.rvf_table(fit).plot()          # rvfplot      residuals vs. fitted
ws.rvp_table(fit, "mpg").plot()   # rvpplot mpg  residuals vs. one predictor
ws.av_table(fit, "mpg").plot()    # avplot mpg   added-variable (partial-regression) plot
ws.avplots_table(fit).plot()      # avplots      every added-variable plot in one image
ws.cpr_table(fit, "mpg").plot()   # cprplot mpg  component plus residual
ws.acpr_table(fit, "mpg").plot()  # acprplot mpg augmented component plus residual
ws.lvr2_table(fit).plot()         # lvr2plot     leverage vs. squared residual
```

`varstable_table(res).plot()` exists alongside `varstable(res)` so every plotting entry point reads
the same way.

All seven accept `ax=` to draw into an axis you own, plus `figsize=`, `title=` and `grid=`. The
scatter kind forwards extra keywords to `Axes.scatter`. `cpr_table` and `acpr_table` also take
`lowess=True` to overlay a LOWESS smooth, matching Stata's option.

`matplotlib` is imported inside the drawing method, so it stays an optional dependency: install it
with `pip install "westata[plot]"`.


**Autocorrelation correlograms: `ac_table(series).plot()` and `pac_table(series).plot()`**

Stata's `ac` and `pac` draw a correlogram with a confidence band; neither returns data, so here the
numbers are exposed first and the drawing is a separate step:

```python
ws.ac_table(vdata["price"], lags=16).plot()    # ac   autocorrelations
ws.pac_table(vdata["price"], lags=16).plot()   # pac  partial autocorrelations
```

Both take `lags=` (Stata's default is `min(n//2 - 2, 40)`), `level=` as a **fraction** (`0.95`, where
Stata writes `level(95)`), `column=` when the input is a wide frame, and `ax=`/`figsize=`/`title=`/
`grid=` for the figure. `to_frame()` gives `lag`, the coefficient, and the two band edges.

The two bands are different in kind, which the plot makes visible at a glance: `ac` uses **Bartlett's
formula** for MA(q), `sqrt((1 + 2*rho_1^2 + ... + 2*rho_{k-1}^2)/n)`, so it widens as the lag grows;
`pac` uses the constant `1/sqrt(n)`, so it stays flat.

A note on `pac`: it is **not** the Yule-Walker recursion. That gives `.42822423` at lag 1 where Stata
prints `.42937017`; Stata takes the last coefficient of an OLS regression of the series on a constant
plus its first *k* lags, and reproducing all twelve lags requires that intercept.

### `prais` and its `corc` option

`corc=True` is a **different table**, not only a different estimate: it drops the transformed
first observation, so it fits `N-1` rows and its total degrees of freedom are `N-2`.

| item | `prais` | `prais, corc` |
|---|---|---|
| banner | `Prais–Winsten AR(1) regression` | `Cochrane–Orcutt AR(1) regression` |
| `Number of obs` | N | **N-1** |
| `Total` df | N-1 | **N-2** |
| `Adj R-squared` | 0.5799 | **0.6068** |

Both variants list coefficients in the **written formula order** with `_cons` last, exactly as
Stata's `e(b)` does — `consumption ~ temp + price + income` prints `temp, price, income, _cons`.

```python
# The `corc` table was captured on icecream.dta; here we use the bundled
# auto.csv columns so this example runs anywhere.
ws.Prais.from_formula("price ~ mpg + weight", df).fit()             # Prais-Winsten
ws.Prais.from_formula("price ~ mpg + weight", df, corc=True).fit()  # Cochrane-Orcutt
```

`prais` and `newey_west` are estimation commands with the standard class form (R2.7). The thin function wrappers are deprecated since 0.3.42 (R-N5): they still work and return the same numbers, but emit a `DeprecationWarning`. Use the class entry point in new code:

```python
ws.Newey.from_formula("price ~ mpg + weight", df, lag=2).fit()
```

> **Argument order, and why `fit()` has no `cov_type`.** `Prais(data, formula)` keeps the
> function's positional order, which is the reverse of every other `from_formula` — 52 call
> sites pass `ws.prais(frame, FORMULA)` positionally, and swapping the two would not raise,
> it would try to parse the frame as a formula. Use `Prais.from_formula(formula, data)` for
> the standard order. Neither `fit()` accepts `cov_type`: Stata's `prais` and `newey_west` have no
> `vce()` option, so the variance is part of the estimator, and offering a `cov_type` would
> promise a choice that cannot be honoured.


### Post-estimation

| Stata | westata |
|---|---|
| `test` | `res.test(...)` |
| `lincom` | `res.lincom(...)` |
| `margins` | `res.margins(...)` |
| `linktest` | `ws.linktest(res)` |
| `suest` | `ws.suest([fit_a, fit_b])` |
| `var_granger` | `ws.var_granger(var_fit)` |
| `summarize` | `ws.summarize(frame, ["y", "x1"])` |
| `ereturn list` | `format_ereturn_list(res)` |
| `predict` | `res.predict(...)` |
| `esttab` / `outreg2` | `ws.etable([...])` |
| `panel_serial` | `ws.panel_serial(data, "y ~ x1 + x2", entity=..., time=...)` |

### `panel_serial`: the Wooldridge panel serial-correlation test

`panel_serial` is **not a Stata built-in and is not on SSC**; it is Drukker's package:

```stata
net install panel_serial, from("http://www.stata.com/users/ddrukker")
```

Its body is four lines: difference the response **and every regressor** (no constant,
clustered on the panel), regress those residuals on their own lag the same way, then
test whether the lag coefficient equals **-0.5**. The null is -0.5 rather than 0
because differencing an AR(1) error leaves `rho - 1`, which is -0.5 when there is no
serial correlation; testing against zero would reject on any data.

```python
# The numbers above come from `lin_1992.dta` (province x t); the guide's `df` is
# auto.csv, so the example builds a synthetic panel from it. The behaviour is the same.
panel_like = df.assign(
    province=(np.arange(len(df)) % 12) + 1,
    t=(np.arange(len(df)) // 12) + 1,
)
result = ws.panel_serial(panel_like, "price ~ mpg + weight", entity="province", time="t")
print(result)
```

**The differences run on the (panel, time) axis, not the row axis.** When a period is
missing, the difference is missing on BOTH sides of the gap. Every panel of
`lin_1992.dta` misses `t == 11`, so the sample is 476 - 56 = **420**; pairing rows
instead keeps 474 and moves `r(corr)` from -0.19258 to -0.20871. Measured against
StataNow 19.5: `corr` within 2.7e-10, `F` within 8.4e-09, `p` within 4.5e-12, with the
printed block byte-identical.

Stata's `, output` prints the first-stage differenced regression before the test block.
That regression is **returned, not discarded** -- the test needs its residuals anyway,
and the differenced equation is an estimate worth reading:

```python
print(result.first_stage.summary())   # the D.y ~ D.x... fit, clustered, no constant
result.first_stage.params             # coefficients, indexed by `d_<name>`
result.first_stage_table()            # the same table as a string
```

`.first_stage` is an ordinary `StataResults`, so `params`/`bse`/`e`/`summary()` all
work on it. Pass `keep_first_stage=False` to skip keeping it. Measured on
`lin_1992.dta`: `.first_stage` gives N = 420, `R-squared = 0.5797`,
`Root MSE = .11179`, `F(9, 27) = 902.61`, and every coefficient and clustered
standard error agrees with Stata to within 5e-7.

```python
res = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit()
res.test("weight")                       # one restriction
res.test("weight", "C(foreign)[T.1]")    # joint
res.lincom("weight + 1000*C(foreign)[T.1]")
```

> **Naming detail.** A factor level's coefficient keeps the formula's spelling, so reference it exactly:
> `C(foreign)[T.1]`, not `foreign`. `test` and `lincom` match names literally, with `*` available as a
> wildcard.

## 断点回归（RD）

Stata 的 RD 不是一条命令，而是四个包。本包全部实现：

| Stata | 本包 | 类别 | 一致性 |
|---|---|---|---|
| `rdrobust` | `RDRobust` / `rd_robust` | 估计 e() | 点估计精确；方差有实测残差 |
| `rdbwselect` | `RDBWSelect` / `rdbwselect` | 估计 e() | 0.09%–0.85% |
| `rdplot` | `RDPlot` / `rdplot` | 估计 e() | **8/8 完全一致** |
| `rddensity` | `RDDensity` / `rddensity` | 估计 e() | **6/6 完全一致** |
| `rdrandinf` | `rdrandinf` | 检验 r() | **观测统计量 1e-11** |
| `rdwinselect` | `rdwinselect` | 检验 r() | **10/10 窗口一致** |
| `rdsensitivity` | `rdsensitivity` | 检验 r() | 网格由 `rdrandinf` 构成 |
| `rdrbounds` | `rdrbounds` | 检验 r() | 结构一致 |
| `rdmc` | `RDMC` / `rdmc` | 估计 e() | Pooled 精确 |
| `rdmcplot` | `RDMCPlot` / `rdmcplot` | 估计 e() | 复用 `rdplot` |
| `rdms` | `RDMS` / `rdms` | 估计 e() | 区间设计 |

> `rdlocrand` **不是命令**，是包名。它的四个命令是 `rdrandinf`、`rdwinselect`、`rdsensitivity`、`rdrbounds`。

### 估计 vs 检验：决定了有没有 `fit()`

判据是 Stata 返回 `e()` 还是 `r()`（见 `docs/API_CONVENTIONS.md` R2.7）：

```python
import numpy as np
import pandas as pd
import westata as ws

# a small RD-shaped sample: the jump is 0.8, the noise 0.4
rng = np.random.default_rng(20240607)
x = rng.uniform(-1, 1, 1000)
y = 0.5 + 0.8 * (x >= 0) + 0.6 * x + rng.normal(0, 0.4, 1000)
rd_frame = pd.DataFrame({"y": y, "x": x})

# e() 类 —— 有类形式，用 fit()
bw = ws.RDBWSelect.from_variables("y", "x", rd_frame, cutoff=0.0).fit()
fit = ws.RDRobust.from_variables("y", "x", rd_frame, cutoff=0.0).fit()
fit.tau

# r() 类 —— 直接返回结果，没有 fit()
test = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.5, 0.5), reps=500, seed=20240607)
test.observed_statistic        # 与 Stata r(obs_stat) 精确一致
test.randomization_pvalue
```

给 `r()` 命令硬造 `fit()` 只是空壳（R1.5），所以本包不给。

### 带宽选择

六个选择器全部实现：

```python
bw = ws.rdbwselect(y, x, cutoff=0.0, order=1)
bw.h["mserd"]        # h 字典，键为选择器名
bw.b["mserd"]        # 偏误带宽
bw.to_frame()
```

### 操控检验与密度图（`rddensity ..., plot`）

`rddensity` 对应的 Stata 绘图选项是 `plot`。本包把结论分成两层：**结果对象**持有数据，
**绘图**只是把它画出来——所以即使没有图形环境也能拿到与 Stata 一致的数值。

```python
# 只算数、不弹窗：Stata 的 `plot` 生成网格，`hide` 只隐藏图形
res = ws.rddensity(x, cutoff=0.0, plot=True, hide=True)

res.test_statistic      # T
res.pvalue              # P>|T|

res.plot_frame()        # 20 行：grid / bw / f / cil / cir / group（= Stata 的 genvars()）
res.hist_frame()        # 51 行：hist_width / hist_center / hist_height / hist_group / hist_endl / hist_endr
```

```python
# 真正画图：返回 matplotlib 的 (figure, axis)，可直接 savefig
res = ws.RDDensity.from_formula("x", rd_frame, cutoff=0.0, plot=True).fit()
res.figure.savefig("rddensity.png", dpi=150)
```

绘图选项与 Stata 同名同义：

| 参数 | 对应 Stata | 取值 |
|---|---|---|
| `plot_n=(10, 10)` | `plot_n()` | 左右各绘制点数 |
| `plot_range=(-2, 2)` | `plot_range()` | 默认为 `[c-3h_l, c+3h_r]` |
| `plot_grid="es"` | `plot_grid()` | `es` 等距 / `qs` 分位数 |
| `est_type="line"` | `plotl_estype()` / `plotr_estype()` | `line` / `point` / `both` / `none` |
| `ci_type="region"` | `plotl_citype()` / `plotr_citype()` | `region` / `line` / `ebar` / `all` / `none` |
| `histogram=True` | `nohistogram` | 直方图默认开启，`False` 关掉 |
| `hist_n=(25, 26)` | `hist_n()` | 左右格数；默认 `ceil(min(sqrt(N), 10*log10(N)))` |
| `hist_width=(2.38, 3.13)` | `hist_width()` | 柱宽；**只给宽度时反推格数，同时给 `hist_n` 则宽度被忽略** |
| `hist_range=(-60, 81)` | `hist_range()` | 默认 `[max(min, c-3h_l), min(max, c+3h_r)]` |

> **直方图分母的坑**：每格高度是「格内观测数 / (`N_l` + `N_r`) / 柱宽」，这里的分母是
> **全样本**两侧计数（senate 上 640+750=1390），不是决定格数的带宽内计数（620+675=1295）。
> 用后者会让所有柱统一高 7.3%，看上去像舍入误差，实为口径错。

> **已对齐（逐点）**：在 `rdrobust_senate.dta` 上，20 行 `grid / f / cil / cir` 全部复现
> Stata（相对误差 < 1e-5），带宽对齐到 1e-12。
>
> 两个容易踩错的口径：曲线存的是 **p 阶**拟合，而置信带用 **q = p+1 阶**拟合
> （`rd_f` 与 `cil/cir` 由此来自不同的拟合）；影响函数以**唯一值 × 频数**为单位，
> 不是逐观测。用错任一处都只表现为一个稳定的比例因子，很难从图形上看出来。

### 局部随机化推断

```python
windows = ws.rdwinselect(x, cutoff=0.0, obsmin=10, obsstep=5, windows=10, reps=1000, seed=20240607)
windows.windows          # [(left, right), ...]
windows.counts_left      # 每个窗口左侧观测数
windows.binomial_pvalues

grid = ws.rdsensitivity(y, x, windows=[0.05, 0.08], effects=[0.5, 0.7], reps=500, seed=1)
bounds = ws.rdrbounds(y, x, window=0.05, gammas=[0.0, 0.1], reps=500, seed=1)
```

### 多断点

`rdmc` 收的是**逐观测的断点列**（对应 Stata 的 `cvar()`），不是断点列表：

```python
# cvar 是逐观测的断点列（对应 Stata 的 cvar()），不是一个断点列表
cvar = np.where(np.arange(y.size) < y.size // 2, 0.5, -0.5)
result = ws.rdmc(y, x, cvar, order=1)
result.weighted_estimate       # 逆方差加权
result.pooled_estimate         # 在 x - cvar 上重跑一次 rdrobust
```

两者是**不同的估计量**，Stata 并排打印，本包也并排报告。

### 三处已知「对不上」，都是 Stata 自身的问题

诚实记录，因为这决定了你能信到哪一位：

1. **`rdwinselect` 的二项 p 值列错行**。Stata 的 `output_line` 把 `pbin` 放在 `nt`/`nc` 前，
   所以打印在 `17/16` 行的 `0.883` 其实是 `bitest(24/46)`。用 Stata 自己打印的计数重算，本包逐个相等。
2. **`rdrandinf` 的置换 p 值不可比**。Stata 用自己的随机数发生器。能精确比的是观测统计量。
3. **`rdmc` 逐断点估计偏 20%**。根因是 `rdrobust` 的带宽，不是 `rdmc` 的加权逻辑——`Pooled` 精确。

## Comparison against Stata

Every command below was run on the same data array through both programs. The data is in
`docs/data/` and the numbers are in `docs/comparison.json`; this section is generated from that file.

**21 commands compared. 10 agree to machine precision (relative difference below 1e-12), 16
to better than 1e-9.** The table is ordered by worst case, so the top rows are where to look first.

| Stata command | N | max rel. diff. in `b` | max rel. diff. in `se` | verdict |
|---|---|---|---|---|
| `xtreg y x1 x2, be` | 1600 | 3.6e-16 | 3.1e-16 | machine precision |
| `xtreg y x1 x2, fe` | 1600 | 4.5e-16 | 3.2e-16 | machine precision |
| `xtreg y x1 x2, re` | 1600 | 1.2e-15 | 9.6e-16 | machine precision |
| `ivregress 2sls y_iv w (x_endog = z1 z2)` | 600 | 6.9e-15 | 6.1e-15 | machine precision |
| `regress price weight mpg, vce(robust)` | 74 | 2.0e-14 | 9.4e-15 | machine precision |
| `regress price weight mpg foreign` | 74 | 3.1e-14 | 7.7e-15 | machine precision |
| `tobit rep78 weight length, ll(0)` | 74 | 1.1e-15 | 2.6e-13 | machine precision |
| `sureg (price weight mpg) (mpg weight foreign)` | 74 | 5.8e-13 | 6.1e-15 | machine precision |
| `sureg (price weight mpg) (mpg weight foreign), vce(robust)` | 74 | 5.8e-13 | 2.0e-14 | machine precision |
| `regress price weight i.foreign` | 74 | 6.8e-13 | 4.2e-16 | machine precision |
| `poisson gear_ratio weight` | 74 | 1.18e-12 | 1.5e-13 | float noise |
| `probit hi weight length` | 74 | 1.06e-11 | 2.38e-12 | float noise |
| `rreg price weight length, nolog` | 74 | 3.5e-13 | 2.70e-11 | float noise |
| `etregress y_treat w, treat(treated = z1 z2) twostep` | 600 | 6.0e-14 | 2.71e-11 | float noise |
| `nbreg count w, dispersion(constant)` | 600 | 1.17e-12 | 4.62e-11 | float noise |
| `qreg price weight length, q(.5)` | 74 | 6.8e-14 | 8.15e-11 | float noise |
| `nbreg count w` | 600 | 4.13e-09 | 8.37e-10 | excellent |
| `logit hi weight length` | 74 | 1.87e-08 | 1.30e-08 | excellent |
| `heckman y_sel w, select(observed = z1 z2) twostep` | 600 | 1.1e-14 | 6.96e-08 | excellent |
| `xtlogit binary x1 x2, fe` | 1600 | 6.20e-08 | 3.21e-05 | very close |
| `xtpoisson count x1 x2, fe` | 1600 | 3.70e-08 | 5.80e-05 | very close |

### `estat bgodfrey` and its `nomiss0` option

Breusch-Godfrey differs from `estat dwatson` in one respect worth knowing before reading the
output: the lagged residuals' leading missing values are **replaced by zero by default**, so
the auxiliary regression keeps the full sample. `nomiss0` leaves them missing instead, and the
auxiliary regression then loses `p` rows.

The statistic is `e(N) * e(r2)` where `e(N)` is the **auxiliary** regression's count, so the
option changes the statistic itself, not merely its degrees of freedom:

| lag | default | `nomiss0` |
|---|---|---|
| 1 | 4.237 | 4.704 |
| 2 | 4.487 | 5.111 |
| 3 | 4.775 | 5.053 |
| 4 | 5.099 | 5.679 |

```python
# The table above was captured from `regress consumption temp price income` on
# icecream.dta; here we use the bundled auto.csv so the example runs anywhere.
fit = ws.Regress.from_formula("price ~ mpg + weight", df).fit()

print(ws.estat_bgodfrey(fit, lags=(1, 2)))                 # zero-fill, full sample
print(ws.estat_bgodfrey(fit, lags=(1, 2), nomiss0=True))   # keep them missing
```

`bgodfrey.ado` refuses to run after `regress, robust`, and so does this function.
`vce(cluster)` is `e(vcetype) = Robust` in Stata's eyes too, so it is refused as well.

### The `tsset` equivalent: `time=`

In Stata, `estat bgodfrey` / `estat dwatson` / `wntestq` / `corrgram` all fetch the time
variable with `_ts ..., sort onepanel` and then build their lags with `tsrevar l(...)` or `L.`.
**`L.` is defined on the time axis**, so when a period is missing from the sample that row's
lag is MISSING rather than the previous row -- joining the two sides of a gap produces a number
that looks plausible and is not Stata's.

This API has no `tsset` step: row order IS time order. When the sample has gaps, hand over the
axis with `time=`:

```python
# A period column plus one deliberately missing period: without `time=` the lag pairs the
# rows on either side of the gap, which is NOT what `L.` does.
time_series = df.assign(year=range(1, len(df) + 1)).drop(index=10).reset_index(drop=True)
gapped = ws.Regress.from_formula("price ~ mpg + weight", time_series).fit()

ws.estat_bgodfrey(gapped, lags=1)              # lags by row order
ws.estat_bgodfrey(gapped, lags=1, time="year")  # lags on `year`; missing across the gap
```

`time=` takes a **column name** or an **array of period values the length of the estimation
sample**; `delta=` is `tsset`'s `Delta:` (default 1, must be a positive integer -- `tsset`
itself refuses fractional periods).

Measured on `icecream.dta` with `time == 5` dropped and the model re-fitted (n = 29):

| command | by row order | `time=` (= Stata) |
|---|---|---|
| `estat bgodfrey, lags(1)` | 3.286 | **4.220** |
| `estat dwatson` | 1.0868969 | **.8930395** |
| `wntestq e1, lags(4)` | 4.3302 | **3.9550** |

With gaps Stata announces them, and this package reproduces the wording exactly:

* `estat bgodfrey` / `estat dwatson`: `Number of gaps in sample = 1` (then a blank line)
* `wntestq` / `corrgram`: `(note: time series has 1 gap)` (`gaps` in the plural)

**The default lag order is `max(1, min(int(n/2) - 2, 40))`** (`ac.ado:71`,
`corrgram.ado:18`). It does not depend on how many parameters the previous regression
estimated, and it is **capped at 40**: at n = 758 Stata reports `chi2(40)`, not the 377 an
`(n-k)//2` rule would give.

Panel data is refused outright: `_ts ..., onepanel` answers `sample may not include multiple
panels` (r(459)), and `areg` / `reghdfe` / `newey_west` / `xtreg` fits answer
`estat bgodfrey not valid` (r(321)).

### `estat ovtest` and its `rhs` option

The default tests powers of the **fitted values**; `rhs=True` tests powers of the **regressors**.
Two details decide the numbers and neither is guessable from the output:

* **Only continuous regressors contribute**, three powers each (`x^2, x^3, x^4` after rescaling to
  `[0, 1]`). Indicator columns are skipped entirely. A model with no continuous regressor at all is
  refused, which is what Stata's "powers of all explanatory variables collinear" means.
* **The powers enter the auxiliary model BEFORE your own regressors**, so a variable of yours that
  duplicates a power is the one omitted. On `grilic.dta` with `expr2 = expr**2`:

  | | F | p |
  |---|---|---|
  | Stata | `F(11, 741) = 1.73` | `0.0626` |
  | without that ordering | `F(10, 741) = 1.27` | `0.2421` |

  The reported `df` counts the surviving **powers**, not the parameters of the auxiliary regression.
* **A model fitted without a constant is refused**, on both paths. `ovtest.ado:7` runs
  `_isfit cons anovaok`, so Stata answers `not appropriate after regress, nocons` (r(301)) for
  `reg y x1 x2, noconstant` + `estat ovtest`. This is a precondition, not an option check — and
  skipping it is dangerous rather than merely untidy: an unguarded default path returned
  `F(3, 195) = 64.86, p = 3.9e-29` on a fit Stata will not even test. (`estat imtest` *does* accept
  a noconstant fit, so the rule is specific to the tests that presuppose a constant.)
* **A regressor that is an exact polynomial of another makes `df` order-dependent**, and this is
  the one case the package cannot reconcile with Stata. With `exper2 = exper**2` beside `exper`
  the auxiliary design holds two columns of the same direction, and which one is omitted changes
  `df`. `OvTestResult.ambiguous` is `True` there and the printed block carries a warning; ordinary
  models never trip it. Measured on StataNow 19.5: turning Stata's internal column reordering off
  (`set tol r 0`) reproduces this package's output exactly, but with it on the omitted column
  depends on variable **storage precision** as well as the values — `recast double` alone moved
  Stata from `df = 8, F = 3525.13` to `df = 7, F = 1.06` on identical numbers. Eleven rounds of
  measurement excluded exact per-column correlation, cumulative sweeps at every tolerance,
  pivoted QR, greedy diagonal elimination, backward elimination and seven column orderings; all
  give a valid maximal independent set, just not Stata's. `_regress` is a compiled built-in with
  no readable source, so its selection rule would have to come from StataCorp.

```python
# `lnw`/`expr2` belong to grilic.dta; the guide's `df` is auto.csv, so the example uses
# continuous columns from it. The behaviour is the same either way.
fit = ws.Regress.from_formula("price ~ mpg + weight", df).fit()
print(ws.estat_ovtest(fit))            # powers of the fitted values
print(ws.estat_ovtest(fit, rhs=True))  # powers of the regressors
```

### Explanatory text Stata prints around a table

Stata's output is more than the numbers: it prints notes, warnings and iteration logs that explain
what happened to the DATA. The package reproduces the ones that are deterministic, and deliberately
does not fabricate the ones that belong to Stata's own optimiser.

| Where | Text | Reproduced |
|---|---|---|
| `estat ovtest, rhs` | `note: <name> omitted because of collinearity.` | yes, in Stata's order |
| `prais` / `prais, corc` | `Iteration k:  rho = 0.0000` ... (full log) | yes, byte-for-byte |
| `xtlogit, fe` | `note: multiple positive outcomes within groups encountered.` + the wrapped group line | yes |
| `xtpoisson, fe` / `xtnbreg, fe` | `note: N group(s) (N obs) dropped because of all zero outcomes` | yes; the wording is command-specific |
| `poisson` / `nbreg` on a non-integer response | `note: noncount dependent variable encountered; ...` / `note: you are responsible for interpretation of non-count dep. variable` | yes |
| `logit` / `probit` | `Iteration 0:  Log likelihood = -45.03321` | yes, the null-model value, exactly |
| any ML estimator whose optimiser did not converge | `Warning: Convergence not achieved.` (last line) | yes |

**Two deliberate omissions.** The ML *intermediate* log-likelihoods come from Stata's `moptimize`
path and cannot be reproduced by a different optimiser; printing our own would look like Stata while
disagreeing on every line. Only `Iteration 0` and the header's exact `Log likelihood = ...` row are
shown. The `prais` / `xtpcse` note about time gaps requires a `tsset` time variable, which those
two estimators' signatures do not take (the serial-correlation commands above do, through
`time=`), so it is not guessed.

The full audit — 9 rounds, 57+ live captures, a scan of 3962 `.ado` files — is in `NOTES_AUDIT.md`.

### `hausman` and its `sigmamore` / `sigmaless` options

`ws.hausman(consistent, efficient, ...)` reproduces Stata's `hausman`. The two sigma options are
sometimes needed when the estimators' VCEs are not directly comparable:

```python
iv = ws.IV2SLS.from_formula("price ~ weight + [mpg ~ length]", df).fit()
ols = ws.Regress.from_formula("price ~ weight + mpg", df).fit()

print(ws.hausman(iv, ols).statistic)                    # Stata: hausman iv ols
print(ws.hausman(iv, ols, constant=True).statistic)     # hausman iv ols, constant
print(ws.hausman(iv, ols, sigmamore=True).statistic)    # hausman iv ols, sigmamore
```

They rescale one VCE **before** differencing — the consistent side for `sigmamore`, the efficient side
for `sigmaless` — by the squared ratio of the `s2` values, where `s2` is `e(sigma)` falling back to
**`e(rmse)` itself** rather than its square.

**The reported `df` is the rank of the differenced matrix, not the number of coefficients.** A rank
that falls short also adds Stata's five-line `Note:` at the top, and a difference that is not positive
definite ends with `(V_b-V_B is not positive definite)`. Measured on grilic with `reg` plus
`ivregress 2sls`, then `hausman iv ols`:

| options | chi2 | df |
|---|---|---|
| default | 3.422654895 | 6 |
| `constant` | 3.422654895 | 7 |
| `sigmamore` | 3.843794583 | 1 |
| `sigmamore constant` | 3.843794583 | 1 |
| `sigmaless` | 3.437051055 | 1 |

Column headings come from the `estimates store` names in Stata. Set `estimation_label` on each result
to match:

```python
# set on the two results before calling hausman:
iv.estimation_label, ols.estimation_label = "iv", "ols"
```

### `estimates table` — several models side by side

`ws.render_estimates_table` reproduces Stata's `estimates table m1 m2 ..., b se`. It is a **different
layout** from `esttab` (no column numbers, no dependent-variable row, a `Legend:` line at the end) and
it accepts any number of models.

```python
fit_a = ws.Regress.from_formula("price ~ mpg", df).fit(cov_type="HC1")
fit_b = ws.Regress.from_formula("price ~ mpg + weight", df).fit(cov_type="HC1")
print(ws.render_estimates_table([fit_a, fit_b], model_names=["a", "b"], se=True))
```

The geometry is fixed and derived: a 14-character gutter, then 13 columns per model; names are
centred and abbreviated past ten characters; values use eight significant figures at or above 1 and
eight decimals below.

**The robust VCE differs between commands.** `regress ..., r` is HC1 while `ivregress ..., r` is HC0,
so a table mixing Regress and IV models needs `cov_type="HC1"` on the Regress fits and `"HC0"` on the IV ones.
Using HC0 throughout scales every Regress standard error by `sqrt(n/(n-k))`.


#### Adding standard errors, p-values or stars

`se`, `pvalues` and `star` select which rows and marks appear; the coefficient `b` is always printed.

```python
print(ws.render_estimates_table([fit_a, fit_b], model_names=["a", "b"], se=True, pvalues=True))
# Stata: estimates table ..., b se p

print(ws.render_estimates_table([fit_a, fit_b], model_names=["a", "b"], se=False, pvalues=True))
# Stata: estimates table ..., b p   -- identical, because `b` is always printed
```

The p row uses **four decimal places with the leading zero** (`0.0000`, `0.0013`), unlike the
coefficient and standard-error cells, which drop the leading zero and trim. It always follows the
standard error, and the legend names the rows printed: `Legend: b/se`, `b/p` or `b/se/p`.

`pvalues` and `star` are mutually exclusive — Stata rejects `..., b se p star(...)`, and so does this
renderer.

### `estimates table`, `esttab` and their options

`ws.render_estimates_table` serves both Stata layouts from one entry point. They are **different
tables**, not a flag on one:

```python
fits = [
    ws.Regress.from_formula("price ~ mpg", df).fit(cov_type="HC1"),
    ws.Regress.from_formula("price ~ mpg + weight", df).fit(cov_type="HC1"),
    ws.IV2SLS.from_formula("price ~ weight + [mpg ~ length]", df).fit(cov_type="HC0"),
]
names = ["ols_a", "ols_b", "tsls"]

print(ws.render_estimates_table(fits, model_names=names, se=True))
# Stata: estimates table ols_a ols_b tsls, b se

print(ws.render_estimates_table(fits, model_names=names, star=(0.1, 0.05, 0.01)))
# Stata: estimates table ..., star(0.1 0.05 0.01)

print(ws.render_estimates_table(
    fits, model_names=names, se=True, star=(0.1, 0.05, 0.01),
    mtitle=True, stats=["N", "r2"],
))
# Stata: esttab ..., se r2 mtitle star(* 0.1 ** 0.05 *** 0.01)
```

| | `estimates table` | `star(...)` | `mtitle=True` (esttab) |
|---|---|---|---|
| rule | `14 + 13n` | `14 + 16n` | `12 + 16n` |
| label gutter | `    Variable \| ` | same | none |
| standard-error row | yes | no | yes |
| value format | 8 significant / 8 decimals | same | 3 significant (4 at or above 1) |
| footer | `Legend: b/se` | `Legend: * p<.1; ...` | `N` / `R-sq` rows + two notes |

**`star()` changes the column width**, and the stars hang *after* a right-aligned number, so a
starred coefficient reaches further right than the error cell beneath it.

`stats` accepts `N`, `r2`, `r2_a` and `rmse`.

#### `esttab` options for the screen table

Passing `mtitle=True` selects the `esttab` layout, and the rows can be driven by the other esttab
cells. For the full set, build an `EsttabOptions` and call the renderer directly:

```python
from westata.results.esttab_options import EsttabOptions
from westata.results.esttab_render import render_esttab_table

options = EsttabOptions(
    second_row="p",          # one of se / t / p / ci; `b` alone still prints t
    stars=True,
    star_levels=(0.05, 0.01, 0.001),   # esttab's default; NOT estimates table's 0.1/0.05/0.01
    keep=("s", "expr"),
    order=("expr", "s"),
    rename={"s": "Schooling"},
    stats=("r2",),           # N always prints; this ADDS to it
)
print(render_esttab_table(fits, names=names, options=options))
```

Five measured behaviours that surprise people:

* `b` **alone still prints the t statistic** — leaving out `se` swaps the second row, it does not
  remove it.
* `b t p` prints **only `p`**: esttab keeps a single second row and the last option wins. `b se p` is
  an error.
* `star(...)` must pair a symbol with a level — `star(* 0.1 ** 0.05 *** 0.01)` works, a bare
  `star(0.1 0.05 0.01)` exits `r(198)`.
* The **column width is derived**: 16 with stars, 13 without, 26 for `ci`.
* `varlabels` **suppresses the blank lines** between coefficient blocks (21 lines become 18).

`notype`, `nomargin` and `margin` are not screen-table options here; see `ESTTAB_SPEC.md` for why.

### Byte-for-byte table layout

The section above compares coefficient VALUES. A separate property is the printed
table itself: column positions, alignment, significant figures and separators. Those
were verified by capturing live Stata output and comparing it character by character,
at several sample sizes rather than one.

Every table below now matches a live capture exactly, at every size tested:

| Table | Sizes verified |
|---|---|
| `var_select_order` | 100, 200, 300, 900, 1500 |
| `var_stable` | 60, 200, 900, 1500 |
| `vec_stable` | 100, 300, 900 |
| `dfuller` | 4 sizes x 2 lag counts |
| `var_lmar`, `var_wle`, `vec_lmar`, `var_granger` | 100, 300, 900 |
| `estat ic` (Regress, absorbed, VAR, zip, zinb) | 2-3 sizes each |
| `estat summarize` | 200, 1500, 3000, and scales 1e-5..1e3 |
| `estat overid`, `estat ovtest`, `estat dwatson` | 2-3 sizes each |
| `logit`, `probit`, `poisson`, `nbreg` headers | 800, 1500 |
| `zip`, `zinb` headers and equation blocks | 300, 1000 |
| `irf_table`, `fevd_table`, `esttab`, `summarize` | 7-39 lines each |

**Testing one sample size is not enough.** Nine of the defects fixed in this release
were invisible on the sample each table was originally built from: a short value in a
right-aligned field, a statistic below one that loses its leading zero, a count that
grows to four digits and gains a separator, a degrees-of-freedom count that widens the
row above it. Each needed a different n or a different scale to surface.

### Remaining known differences

Six differences are numerical rather than presentational and are recorded rather than
papered over:

* `estat vif`'s 1/VIF in the ninth significant figure;
* `var_stable`'s eigenvalues at n >= 300, ninth figure, which the modulus column inherits;
* VECM coefficients in the last printed digit;
* `zip`/`zinb` coefficients in the seventh significant figure.

No format string can close a gap that begins in the estimate itself.


### Side-by-side detail

#### `xtreg y x1 x2, be`

Dataset: `panel` — 1600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.46407763 | 1.46407763 | 0.09044027402 | 0.09044027402 |
| `x2` | -0.9911839003 | -0.9911839003 | 0.1898587281 | 0.1898587281 |
| `Intercept` | 1.838528861 | 1.838528861 | 0.07239053303 | 0.07239053303 |

#### `xtreg y x1 x2, fe`

Dataset: `panel` — 1600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.487257092 | 1.487257092 | 0.03864462641 | 0.03864462641 |
| `x2` | -0.7551388425 | -0.7551388425 | 0.02286842338 | 0.02286842338 |
| `Intercept` | 1.842559819 | 1.842559819 | 0.02176233024 | 0.02176233024 |

#### `xtreg y x1 x2, re`

Dataset: `panel` — 1600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.484380977 | 1.484380977 | 0.03552691621 | 0.03552691621 |
| `x2` | -0.7584868078 | -0.7584868078 | 0.0227007311 | 0.0227007311 |
| `Intercept` | 1.842531408 | 1.842531408 | 0.07229521854 | 0.07229521854 |

#### `ivregress 2sls y_iv w (x_endog = z1 z2)`

Dataset: `sim` — 600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x_endog` | 2.09282723 | 2.09282723 | 0.05198730455 | 0.05198730455 |
| `w` | 0.5002117913 | 0.5002117913 | 0.03644423176 | 0.03644423176 |
| `Intercept` | 1.030126954 | 1.030126954 | 0.0385398934 | 0.0385398934 |

#### `regress price weight mpg, vce(robust)`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 1.746559158 | 1.746559158 | 0.7778369564 | 0.7778369564 |
| `mpg` | -49.51222067 | -49.51222067 | 95.80740087 | 95.80740087 |
| `Intercept` | 1946.068668 | 1946.068668 | 4213.792651 | 4213.792651 |

#### `regress price weight mpg foreign`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 3.46470583 | 3.46470583 | 0.6307489576 | 0.6307489576 |
| `mpg` | 21.85360382 | 21.85360382 | 74.22113859 | 74.22113859 |
| `foreign` | 3673.060378 | 3673.060378 | 683.9782707 | 683.9782707 |
| `Intercept` | -5853.695656 | -5853.695656 | 3376.987425 | 3376.987425 |

#### `tobit rep78 weight length, ll(0)`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0007198789353 | -0.0007198789353 | 0.0004311819354 | 0.0004311819354 |
| `length` | 0.008090822232 | 0.008090822232 | 0.01502867365 | 0.01502867365 |
| `Intercept` | 4.065071154 | 4.065071154 | 1.647842033 | 1.647842033 |

> Stata stores var(e.rep78) = 0.807583; our /sigma = 0.898656 and 0.898656^2 = 0.807583. Slopes match to 1e-15.

#### `sureg (price weight mpg) (mpg weight foreign)`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `price:weight` | 1.335250983 | 1.335250983 | 0.6263626215 | 0.6263626215 |
| `price:mpg` | -117.9644778 | -117.9644778 | 84.00853315 | 84.00853315 |
| `price:_cons` | 4645.845099 | 4645.845099 | 3509.1146 | 3509.1146 |
| `mpg:weight` | -0.006746266877 | -0.006746266877 | 0.0006230708757 | 0.0006230708757 |
| `mpg:foreign` | -2.101224951 | -2.101224951 | 1.049174135 | 1.049174135 |
| `mpg:_cons` | 42.29206513 | 42.29206513 | 2.116824119 | 2.116824119 |

> Stata repeats each name once per equation, so positions are used.

#### `sureg (price weight mpg) (mpg weight foreign), vce(robust)`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `price:weight` | 1.335250983 | 1.335250983 | 0.7599374481 | 0.7599374481 |
| `price:mpg` | -117.9644778 | -117.9644778 | 91.70326703 | 91.70326703 |
| `price:_cons` | 4645.845099 | 4645.845099 | 4053.055856 | 4053.055856 |
| `mpg:weight` | -0.006746266877 | -0.006746266877 | 0.0005313701289 | 0.0005313701289 |
| `mpg:foreign` | -2.101224951 | -2.101224951 | 1.092650401 | 1.092650401 |
| `mpg:_cons` | 42.29206513 | 42.29206513 | 1.746566117 | 1.746566117 |

#### `regress price weight i.foreign`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 3.320736771 | 3.320736771 | 0.3958784154 | 0.3958784154 |
| `C(foreign)[T.1]` | 3637.001296 | 3637.001296 | 668.5829516 | 668.5829516 |
| `Intercept` | -4942.843954 | -4942.843954 | 1345.590935 | 1345.590935 |

> Stata labels the level `1.foreign`; the CSV stores 0/1 so our label is `C(foreign)[T.1]`. The estimates agree.

#### `poisson gear_ratio weight`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.00014941959 | -0.00014941959 | 8.774112833e-05 | 8.774112833e-05 |
| `Intercept` | 1.54811402 | 1.54811402 | 0.2657715184 | 0.2657715184 |

#### `probit hi weight length`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0003137140304 | -0.0003137140304 | 0.0007026668139 | 0.0007026668139 |
| `length` | -0.057869104 | -0.05786910401 | 0.02627042341 | 0.02627042341 |
| `Intercept` | 11.8161567 | 11.8161567 | 3.249590634 | 3.249590634 |

#### `rreg price weight length, nolog`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.6670513483 | -0.6670513483 | 0.5687771336 | 0.5687771336 |
| `length` | 37.72364884 | 37.72364884 | 19.85283308 | 19.85283308 |
| `Intercept` | -93.82767292 | -93.82767292 | 2183.280907 | 2183.280906 |

#### `etregress y_treat w, treat(treated = z1 z2) twostep`

Dataset: `sim` — 600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `y:w` | 0.885450556 | 0.885450556 | 0.04264076704 | 0.04264076704 |
| `y:treated` | 1.359499616 | 1.359499616 | 0.1868684707 | 0.1868684707 |
| `y:Intercept` | 1.14523925 | 1.14523925 | 0.1243893358 | 0.1243893358 |
| `treat:z1` | 0.8247960006 | 0.8247960006 | 0.07556662354 | 0.07556662354 |
| `treat:z2` | -0.4380828094 | -0.4380828094 | 0.06418698055 | 0.06418698055 |
| `treat:Intercept` | 0.46625764 | 0.46625764 | 0.06124320345 | 0.06124320345 |

#### `nbreg count w, dispersion(constant)`

Dataset: `sim` — 600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `w` | 0.595274193 | 0.595274193 | 0.03809570461 | 0.03809570461 |
| `Intercept` | 0.4996785731 | 0.4996785731 | 0.04863632927 | 0.04863632927 |

> NB1: Var = mu(1 + delta*mu). Both sides store lndelta.

#### `qreg price weight length, q(.5)`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 1.231139381 | 1.231139381 | 1.535295882 | 1.535295881 |
| `length` | -8.129977876 | -8.129977876 | 53.58860451 | 53.5886045 |
| `Intercept` | 2982.599558 | 2982.599558 | 5893.313894 | 5893.313893 |

#### `nbreg count w`

Dataset: `sim` — 600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `w` | 0.6634965543 | 0.6634965531 | 0.04272214976 | 0.04272214972 |
| `Intercept` | 0.4538139093 | 0.4538139112 | 0.04578444104 | 0.04578444101 |

> e(b) is on the lnalpha scale in both; alpha = exp(lnalpha).

#### `logit hi weight length`

Dataset: `auto` — 74 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0007593003302 | -0.0007593003307 | 0.001423994447 | 0.00142399446 |
| `length` | -0.1005478428 | -0.1005478447 | 0.05186548617 | 0.05186548673 |
| `Intercept` | 21.10931077 | 21.10931113 | 6.46264589 | 6.462645974 |

#### `heckman y_sel w, select(observed = z1 z2) twostep`

Dataset: `sim` — 600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `y:w` | 1.159484099 | 1.159484099 | 0.05671698849 | 0.05671698849 |
| `y:Intercept` | 1.061586534 | 1.061586534 | 0.1089878615 | 0.1089878619 |
| `select:z1` | 0.8260395337 | 0.8260395337 | 0.07739636536 | 0.07739637075 |
| `select:z2` | -0.5280892434 | -0.5280892434 | 0.06525157616 | 0.06525157929 |
| `select:Intercept` | 0.3940601347 | 0.3940601347 | 0.06082757555 | 0.06082757746 |
| `lambda` | 0.631022215 | 0.631022215 | 0.1786437028 | 0.1786437035 |

> Stata reports a Mills-ratio coefficient and two `_cons`; positions are used.

#### `xtlogit binary x1 x2, fe`

Dataset: `panel` — 1600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 0.9643481998 | 0.9643482478 | 0.1122940975 | 0.1122904893 |
| `x2` | -0.6155301523 | -0.6155301905 | 0.06679084262 | 0.0667899936 |

> Conditional logit: the intercept is conditioned out, so only slopes compare.

#### `xtpoisson count x1 x2, fe`

Dataset: `panel` — 1600 observations on the Stata side.

| Parameter | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 0.4878093781 | 0.48780936 | 0.03574819113 | 0.03574611928 |
| `x2` | -0.2964989705 | -0.2964989666 | 0.02157539189 | 0.02157489697 |

> Conditional Poisson: only slopes compare.


### Why some observation counts differ

Some rows above show a different `N` on each side. None is a mistake, and each is one of three
things:

| Command | Stata `e(N)` | westata `nobs` |
|---|---|---|
| `xtreg, be` | 1600 | 200 |
| `tobit` | 74 | 69 |
| `sureg` | 74 | 148 |
| `sureg vce(robust)` | 74 | 148 |
| `heckman twostep` | 600 | 354 |
| `xtlogit, fe` | 1600 | 1488 |
| `xtpoisson, fe` | 1600 | 1592 |

1. **What `e(N)` counts.** `sureg` is a system: Stata reports the *per-equation* sample size,
   westata the length of the stacked residual vector (equations x rows), which is what its result
   object validates `nobs` against. Two equations on 74 rows give 74 and 148.
2. **Missing values are dropped.** `tobit` on `rep78` loses the 5 observations where `rep78` is
   missing, so the estimation sample is 69, while Stata's `e(N)` still reports 74.
3. **Conditioning and collapsing.** `xtlogit, fe` and `xtpoisson, fe` condition out entities whose
   outcome never varies; `xtreg, be` collapses to one observation per entity. We report the rows
   that survived, Stata the rows that entered.

In every case the coefficients and standard errors agree to the precision shown in the table
above, which is the check that matters. The counts are listed because a silent 148-versus-74
would read as a defect.

## What 0.4.1 added

Ten pieces of functionality, and two of them change numbers rather than only
extending the surface.

### ARCH-in-mean, and negative GARCH weights

`arch` the package has no ARCH-in-mean, and it constrains `beta >= 0`. Both matter
for the same reason: when the data want a V-shaped variance or a negative GARCH
weight, going through that package puts the estimate on a boundary.

```python
rng = np.random.default_rng(9901)
n = 400
y = np.zeros(n)
e = rng.normal(size=n)
h = np.zeros(n)
h[0] = 1.0
for t in range(1, n):
    h[t] = 1.0 + 0.30 * e[t - 1] ** 2 - 0.12 * h[t - 1]
    if h[t] <= 1e-8:
        h[t] = 1e-8
    y[t] = np.sqrt(h[t]) * e[t]

finite_beta = ws.GARCH(y, p=1, q=1).fit()
print(round(float(finite_beta.params["beta[1]"]), 7))
```

When `beta` lands on the boundary the model refits on a self-built likelihood,
which reaches `beta -.0775982` against Stata's `-.07730527`. On ordinary data the
fit never enters that path -- there is a test asserting the fallback does not fire
when `beta` is interior.

`GARCH(archm=True)` is the same engine: the ARCHM regressor is the LAGGED
conditional variance, so the mean and variance equations are mutually recursive
and no library model expresses it.

### ARIMA's default trend changed

Stata's bare `arima` includes a constant whatever the differencing order, and with
`d = 1` that constant is the drift. This package used to drop it when `d > 0`, on
the reasoning that statsmodels rejects `trend="c"` for integrated models -- true
about the backend, wrong about Stata.

```python
trended = ws.ARIMA(np.cumsum(np.random.default_rng(7).normal(size=200)), order=(1, 1, 0)).fit()
print("const" in list(trended.param_names))
```

All four of `arima(1,0,0)`, `arima(1,1,0)`, `arima(0,0,1)` and `arima(1,0,1)` now
agree with Stata to `1.2e-7`.

### Missing responses in `nl`

`nl` used to raise "Residuals are not finite in the initial point" when the
response carried a `NaN`. It now drops the row, as Stata does. Only the columns the
EXPRESSION names are considered -- dropping across the whole frame also discarded
rows whose missing value sat in a WEIGHT column, which is legitimate outside the
estimation sample, and that mistake broke 23 weight tests before it was caught.

### Smaller additions

`regress(mse1=True)` asserts the error mean square at 1, so `e(rmse)` is exactly
`1.0` while `e(mss)`, `e(rss)`, `e(r2)` and the coefficients are untouched.
`nl(hasconstant=)` declares a constant term when the automatic inference does not
recognise one. `teffects psmatch(nn_variance=)` exposes the variance pass's match
count -- Stata's `nn()` inside `vce(robust, nn(#))`, separate from the point
estimate's `nn()` -- defaulting to Stata's 2.

`teffects psmatch(psm_adjustment=)` selects the Abadie-Imbens (2016) first-stage
correction. It is **on by default**, because that is the branch `teffects psmatch`
prints; `psm_adjustment=False` gives Stata's undocumented `nocorrection` branch.
Measured on `nsw_dw` + `cps_controls` (n = 16,177): `751.8994` with the correction
against `765.7108` without, for Stata's `751.8995` and `765.7108`. Getting this
default wrong is not cosmetic -- every caller saw a standard error 1.84% high while
the point estimate was identical.

`estat granger` is new: the no-anticipation test after `didregress`, reachable as
`ws.estat_granger(fit)` or `fit.estat_granger()`.

### Dynamic forecasting: `fcast`

`fcast compute` writes four variables per endogenous variable and `fcast graph` draws them.
The suffixes are `_se`/`_lb`/`_ub` -- reading only the help file's prose makes `_lo`/`_hi` an easy
guess, and running it is what settles the question.

```python
rng = np.random.default_rng(4401)
n = 120
y1 = np.zeros(n)
y2 = np.zeros(n)
for t in range(1, n):
    y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()

fitted = ws.VAR(pd.DataFrame({"y1": y1, "y2": y2}), lags=2).fit()
outcome = fitted.fcast("f_", step=4)
print(list(outcome.to_frame().columns))
```

The point forecasts are exact against Stata (`5.55e-16`). The standard errors are not: Stata
computes their parameter-uncertainty term in `_varfstd`, and `which _varfstd` reports that as a
BUILT-IN command -- it is compiled into Stata. This package substitutes the delta method over
`stata_cov_params`, which lands within `0.78%`. For `vec` the substitute is a finite-sample scale
and the residual is a constant `0.3384%`.

`dynamic()` starts the recursion inside the sample:

```python
inside = fitted.fcast("d_", step=3, dynamic=-3)
print(round(float(inside.values[0, 0]), 8))
```

A NEGATIVE value is the one that reaches into the sample: `-3` on a 120-row sample begins at row
118, which is Stata's `dynamic(118)`. Measured `4.3e-13` against Stata. The trap that cost two
rounds of this investigation: Stata's `lags(2)` means lag 2 ONLY, while `lags(1/2)` means lags 1
and 2. This package's `VAR(..., lags=2)` is the latter, so comparing against `lags(2)` silently
compares two different models.



### An accepted difference: the VECM cointegrating `chi2`

`vec`'s `Cointegrating equations` block prints a `chi2` for each cointegrating relation. Stata's
`_vecauxdisp.ado` produces it with

```stata
quietly test [_ce1]:`vlist'
```

so the statistic is a **joint Wald test** on beta's free entries,

```
chi2 = b_free' V_beta^-1 b_free            (df = K - r)
```

with `V_beta` the free block of Stata's internal `e(V_beta)`. The OFF-DIAGONAL of that block is
essential: on `mpyr.dta` (`vec logmr logy r, lags(2) rank(1)`) its correlation is `-0.3986`, so

| | `chi2` |
|---|---|
| joint Wald `b'V^-1b` | **794.115468** |
| Stata | **794.1155** |
| this package (diagonal sum) | 927.74 |

On a second dataset the same joint form gives 3532.716610 against Stata's 3532.717 (this
package's diagonal sum: 3425.16). `P>chi2` is `0.0000` on both sides in both datasets, so the
inference is unchanged.

WHY THIS IS ACCEPTED RATHER THAN FIXED. Stata does not expose `V_beta` through `e()` -- it is an
internal matrix posted only while `_vecauxdisp.ado` renders the table. Four ways to rebuild it
were measured and rejected:

* statsmodels' `cov_params_default` beta block has the wrong correlation (`+0.18` against
  `-0.40` on mpyr, `+0.24` against `+0.17` on the second dataset);
* the textbook Johansen form `(alpha' Sigma^-1 alpha)^-1` times `Sigma` misses by 775x and
  9e6x on the two datasets;
* a numerical Hessian of the concentrated likelihood gives `chi2` 712.34 and 3449.18, with
  correlations `-0.451` and `0.244` -- the direction is wrong, not just the scale;
* the printed beta standard errors carry only 6 decimals, too coarse to recover the
  off-diagonal by inversion.

The formula is therefore KNOWN and VERIFIED (the joint Wald rows above match to 4e-8), but the
input matrix cannot be obtained here. Fitting a correction to the two observed `chi2` values would
be tuning, not implementation -- it would fail on the next dataset -- so the diagonal-only value
is kept and the difference documented. Everything else in the `vec` table, including the
cointegrating `_cons`, the beta and alpha coefficients, the equation constants and their standard
errors, matches Stata exactly.
`fcast` after `svar` is refused -- by Stata, not by this package:

    fcast compute may not be used after fitting an overidentified SVAR model
    to get these statistics for the underlying VAR, fit it with var, then run fcast compute
    r(498)

Stata refuses even when the restrictions are exactly identifying, so the gate is the MODEL TYPE.
`ws.fcast_compute` raises with that same advice rather than answering with a reduced-form forecast
under a structural name.

`fcast` after `ivsvar` IS allowed, and its numbers equal the `var` forecast to `+0.00e+00` -- the
structural constraints shape how shocks are interpreted, not the conditional mean. That is why
`ivsvar` here keeps a real `VARResults` inside and reuses one implementation. `ws.ivsvar` implements
Stata's `gmm` estimator with one target shock, following `_ivsvar_gmm.ado:79-94` for the reduced
form and `:199` for the moment condition.

### What 0.4.1 does not do

`didregress vce(hc2)` stays refused. Solving its finite-sample factor across four
Stata-generated fixtures returns a NEGATIVE absorbed-variable count, so the formula
we have does not describe the path Stata takes -- and answering with it would
report a standard error that is right on some data and 62% wrong on others.

ARIMA's `diffuse` and `condition` are not offered. The default already reproduces
Stata's `plain` likelihood to `2e-7` for an AR model and `8e-8` with an MA term;
the other two need a self-built Kalman filter.

## Known deviations

Three kinds of difference exist in the tables above, and they are not the same thing.

### A finite-sample convention, not an error

**`logit hi weight, vce(robust)`**

| | standard error of the slope |
|---|---|
| Stata `vce(robust)` | 0.0009007456262 |
| westata `cov_type='HC1'` | 0.0009069792356 |
| westata `cov_type='HC0'` | 0.000894638807 |

`HC1` differs from Stata by 0.69%, `HC0` by 0.68%. The ratio of our `HC1` to Stata's is 1.0069204992, and `sqrt(n/(n-1))` is 1.0069204978: Stata's robust VCE for this command divides by `n-1`, while statsmodels-style `HC1` divides by `n-k`. Neither is wrong; they are different finite-sample adjustments. For `regress`, Stata uses `n/(n-k)` and our `HC1` matches it exactly — the divergence is specific to the likelihood-based commands.

### A scale difference between the two APIs

`tobit` reports the error scale differently: Stata stores `var(e.rep78)` in `e(b)`, while westata
exposes `/sigma`. The relationship is exact:

```
Stata  var(e.rep78) = 0.807583
westata       /sigma = 0.898656
0.898656**2          = 0.807583
```

So the slopes match to 1e-15 and the scale agrees as its square root. A table that compared the two
directly would show an 11% "difference" that is entirely a units question.

### Commands graded E1

15 of the 93 registry entries measurably deviate on at least one
invocation. The full reasoning is in `docs/GAP_REGISTER.md`; the summary:

| Command | Worst measured | Why |
|---|---|---|
| `xtgls` | 5.5e-07 | Rank-deficient `Sigma` (more panels than periods) used to be the worst entry here at **3.4e+00**. It is fixed: Stata's `xtgls.ado:357` inverts through `syminv()` — a symmetric **pivot sweep** producing a g2-inverse, not the Moore-Penrose one. Implementing that reproduces Stata's `e(b)` and `e(V)` to 5.5e-07, and of the 593,775 possible rank-6 pivot sets exactly one matches, so the rule is identified rather than fitted. |
| `teffects nnmatch` | 7.1e-02 | Standard error only — the point estimate is exact (3.6e-15). Relies on compiled Mata. |
| `frontier` | 4.3e-02 | `distribution(exponential)` only, where `sigma_u` is nearly unidentified on the test data. The likelihood at Stata's estimates matches exactly. |
| `bsqreg` | 3.0e-02 | Bootstrap VCE. Coefficients are exact (3.4e-16); a resampling estimator has not converged at any finite replicate count. |
| `permute` | 1.2e-02 | Stata's shuffle order is not reproducible from its output. |
| `arima` | 5.5e-03 | Optimiser stopping point; our likelihood is *higher* than Stata's. |
| `rreg` | 1.0e-03 | Final biweight case weights. |
| `xtlogit, pa` | 1.1e-03 | GEE working-correlation handling (measured on the P9 fixture). On the 30x6 reference panel of `retest/stata_output/panel.md` the same command is at **2.4e-07**, so the size of this is data-dependent. |
| `xttobit` | 2.3e-05 | **Stata's own stopping point**, on the `_cons` row only. At Stata's printed estimates the likelihood is *lower* (`-160.4907664596`) than at ours (`-160.4907664594`) and its score there is `~6e-05` against `<1e-6` at our point; the slopes, off that flat direction, agree to 1e-07. |
| `heckman` | 1.9e-05 | Two-step standard errors. The ML path is a separate, exact estimate. |

One capability is **absent rather than approximate**: `teffects nnmatch, biasadj()` raises
`UnsupportedError`.

Several of these are provably irreducible rather than unfinished — a rank-deficient system has no
unique answer; some commands call compiled bytecode with no readable source; matching Stata's stopping
point would mean reporting a worse optimum; a bootstrap cannot match pointwise at any finite replicate
count.

## Reproducing every number here

```bash
# The datasets (auto.dta is Stata's own, the other two are generated with recorded seeds)
.venv/Scripts/python.exe docs/build_doc_data.py

# Re-run every comparison against live Stata and rewrite comparison.json
.venv/Scripts/python.exe docs/collect_comparison.py
```

Both scripts need a Stata licence. The test suite does not — it replays committed captures:

```bash
.venv/Scripts/python.exe -m pytest -q
```

`tests/test_readme_examples.py` executes the code blocks in the README; the same discipline applies
here, and the examples above are exercised by `docs/verify_guide.py`.
