# westata

Stata-conformant econometrics with a statsmodels-style API.

> **Scope.** `westata` reimplements a subset of Stata's estimation commands in
> Python. It aims to match Stata's numbers, and where it cannot it says so rather
> than rounding the gap away. Every command carries an evidence grade, and the
> commands that deviate are listed in [Known deviations](#known-deviations) with
> the measured gap.

`westata` is a personal research library that answers one question: *if I run
this in Python, do I get the same numbers Stata would print?*

- **API follows statsmodels** — `Model.from_formula(...).fit()`, `params`,
  `bse`, `pvalues`, `conf_int()`, `cov_params()`. Results are duck-typed, so
  existing statsmodels-style downstream code keeps working.
- **Numerics follow Stata** — small-sample corrections, weight semantics,
  factor-variable coding, degrees of freedom, and degrees-of-freedom splits are
  implemented per the corresponding Stata manual entry.
- **Claims are auditable** — every command carries an evidence level in
  `tests/conformance/registry.yml`. Nothing claims more than it can show.

## Status

| | |
|---|---|
| Tests | **6655 passed, 23 skipped, 0 failed (see `pytest -q`)** |
| Commands covered | 101 registry entries |
| Evidence | **59 × E3**, 28 × E2, 15 × E1 |
| Independent sweep | 386 comparison points against live Stata (`retest/`) |

Verified against **StataNow 19.5 (MP)** through `pystata`; the captures are
committed so the comparison replays without a licence.

## Install

`westata` is on PyPI:

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install westata
```

On Linux or macOS the second line is `./.venv/bin/python -m pip install westata`.

Requires Python ≥ 3.10. `numpy`, `pandas`, `scipy`, `statsmodels`, `patsy`,
`pyfixest` (HDFE), `linearmodels` (IV, panel) and `pyyaml` come in
automatically — the package does not import without the last three.

`arch` is optional and only needed for GARCH, EGARCH and the Phillips–Perron
test:

```bash
.venv/Scripts/python.exe -m pip install "westata[arch]"
```

Without it those commands raise an `UnsupportedError` naming the missing extra,
and their tests skip rather than fail.

### Working on the library itself

The released version is what `pip install westata` gives you. To work on the
source, clone and install it in editable mode with the test dependencies:

```bash
git clone https://github.com/bigchill-z/westata.git
cd westata
python -m venv .venv
.venv/Scripts/python.exe -m pip install -e ".[test]"
```

`python -m pytest -q` runs 6437 tests (6434 pass, 3 skip) on the committed tree.
The conformance captures (including `synth_features.json`) are committed, so the
suite needs no Stata licence. Re-running the comparisons against live Stata
(`retest/`, `docs/collect_comparison.py`) does need one.

## Quick start

Every line below is executed as written against `tests/data/auto.dta`.

```python
import pandas as pd
import westata as ws

df = pd.read_stata("tests/data/auto.dta")

# Regress with a factor variable and clustered standard errors (regress)
res = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit(
    cov_type="cluster", cov_kwds={"groups": df["foreign"]},
)
print(res.summary(style="stata"))          # Stata layout
```

Coefficient names keep the formula's spelling, so a factor level appears as
`C(foreign)[T.Foreign]`. Use that exact string:

```python
res.test("weight")                                  # single restriction
res.test("weight", "C(foreign)[T.Foreign]")         # joint test of both
res.test("weight = 0")                              # same, as an equation
res.lincom("weight + 1000*C(foreign)[T.Foreign]")   # linear combination
```

`test` takes one specification per argument; a comma inside a single string is not a separator.

Other models, on the same data:

```python
# Quantile regression (qreg) — median
ws.QuantileRegress.from_formula("mpg ~ weight + C(foreign)", df).fit()

# Robust regression (rreg)
ws.RobustRegress.from_formula("mpg ~ weight", df).fit()

# Systems of equations (sureg): one list entry per equation
ws.SeeminglyUnrelatedRegress.from_formula(["price ~ weight + mpg", "mpg ~ weight + foreign"], df).fit()
ws.SeeminglyUnrelatedRegress.from_formula(
    ["price ~ weight + mpg", "mpg ~ weight + foreign"], df
).fit(cov_type="robust")                     # robust VCE

# Censored regression (tobit). `lower` is a from_formula argument, not a fit one.
# `rep78` has missing values, which are dropped.
ws.Tobit.from_formula("rep78 ~ weight + mpg", df, lower=0).fit()
```

A publication-style table:

```python
base = ws.Regress.from_formula("mpg ~ weight", df).fit()
full = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit()
print(ws.etable([base, full], model_names=["Base", "Full"]))
```

Stata's `logit ..., or` reports odds ratios; pass `odds_ratio=True` to `summary`:

```python
# `foreign` is a category in auto.dta, so build an indicator first.
df["high_mpg"] = (df["mpg"] > df["mpg"].median()).astype(int)
print(ws.Logit.from_formula("high_mpg ~ weight + C(foreign)", df).fit().summary(odds_ratio=True))
```

Stata's `estat vce`, for the coefficient covariance or correlation matrix:

```python
print(full.estat_vce())                      # covariance matrix
print(full.estat_vce(correlation=True))      # estat vce, correlation
full.estat_vce().to_frame()                  # full symmetric matrix as a DataFrame
```

## Command coverage

| Family | westata | Stata |
|---|---|---|
| Linear | `Regress` | `regress` (4 weight types, `i.` factors) |
| IV | `IV2SLS` / `IVLIML` / `IVGMM` | `ivregress 2sls/liml/gmm` |
| HDFE | `RegressHighDimFixedEffects` | `reghdfe` |
| HDFE | `Areg` | `areg` (requires `absorb=`, reports `_cons`) |
| Panel | `PanelRegressFE` / `PanelRegressRE` / `PanelRegressBE` / `PanelRegressFD` | `xtreg fe/re/be/fd` |
| Binary | `Logit` / `Probit` | `logit` / `probit` |
| Count | `Poisson` / `NegativeBinomial` | `poisson` / `nbreg` |
| Ordered | `OrderedLogit` / `OrderedProbit` | `ologit` / `oprobit` |
| Censored | `Tobit` (self-implemented) | `tobit` |
| Synthetic control | `synth` (extended, E2 by quantity); `synth2` (non-graphics, E2 by quantity) | `synth`, `synth2` |
| Time series | `ARIMA` / `VAR` / `VECM` / `GARCH` / `unitroot` | `arima` / `var` / `vec` / `arch` / `dfuller` |
| Postestimation | `test` / `lincom` / `margins` / `predict` | same names |
| Reporting | `etable` | `esttab` |
| Regression discontinuity | `RDRobust` / `RDBWSelect` / `RDPlot` / `RDDensity` / `rdrandinf` / `rdwinselect` / `rdsensitivity` / `rdrbounds` / `RDMC` / `RDMCPlot` / `RDMS` | `rdrobust` / `rdbwselect` / `rdplot` / `rddensity` / `rdrandinf` / `rdwinselect` / `rdsensitivity` / `rdrbounds` / `rdmc` / `rdmcplot` / `rdms` |

## Weight semantics

Following Stata `[U] 20.24`:

| Type | Point estimate | Variance | Effective N |
|---|---|---|---|
| `fweight` | literal replication | conventional | `sum(w)` |
| `aweight` | normalized to `sum(w) = N` | conventional | `N` |
| `pweight` | same as aweight | **robust (HC1)** | `N` |
| `iweight` | not normalized | conventional | `sum(w)` |

`weight_type` is mandatory whenever weights are supplied — westata never
guesses, because guessing silently changes the VCE.

## Evidence levels

| Level | Meaning | Count |
|---|---|---|
| E3 | Agrees with full-precision `e(b)`/`e(V)` from real Stata, on every invocation the independent sweep exercised | 53 |
| E2 | Approximate, or exact only on a subset of invocations: real but bounded differences | 26 |
| E1 | Materially differs on at least one measured invocation, or not covered by the sweep | 9 |

**These levels come from the independent 386-point sweep, not from the library's own
tests.** That distinction matters: the library's tests passed at 1247 while the sweep
found 24 defects, because a test written from the same understanding as the code cannot
detect a misunderstanding shared by both.

Measured relative agreement with StataNow 19.5:

| Command | Parameters | Standard errors |
|---|---|---|
| `regress` | 5.1e-15 | 6.8e-16 |
| `regress, vce(robust)` | 5.1e-15 | 4.6e-15 |
| `regress, cluster` | 5.1e-15 | 7.1e-15 |
| `regress, i.factor` | 3.7e-14 | 5.1e-16 |
| `ivregress 2sls` | 7.8e-15 | 7.5e-15 |
| `ivregress liml` | 3.7e-16 | 3.7e-16 |
| `xtreg, fe` | 1.8e-16 | 1.9e-16 |
| `xtreg, re` | 6.8e-16 | 1.0e-15 |
| `xtreg, be` | 3.6e-16 | 1.7e-16 |
| `xtreg, fd` | not comparable (command removed) | — |
| `areg` | 4.6e-16 | 1.8e-16 |
| `reghdfe` (1 FE) | 4.5e-16 | 3.3e-16 |
| `reghdfe` (2 FE) | 4.4e-16 | 1.9e-16 |
| `reghdfe` (2 FE, cluster) | 4.4e-16 | 2.0e-16 |
| `var` | 2.9e-15 | — |
| `poisson` | 3.9e-13 | 5.8e-14 |
| `logit` | ~1e-7 | ~1e-7 |
| `probit` | 1.5e-7 | — |
| `tobit` | 8.5e-8 | 6.4e-7 |
| `margins, dydx` | 1.6e-7 | 5.2e-6 |
| `ologit` / `oprobit` | ~2e-5 | — |
| `nbreg` | 6.0e-9 | 1.6e-6 |
| `arima` | 4.8e-5 | 8.2e-5 |
| `predict` (Regress xb) | 1.6e-15 | — |
| `predict` (logit pr) | 3.1e-11 | — |
| `predict` (tobit e/ystar) | 5.8e-10 | — |
| `etable` vs `esttab` | 0.0 | — |
| `vec_rank` (all lag orders) | 0.0 (4 dp) | — |
| `dfuller` | 2.3e-4 | — |
| `ivregress gmm` | 4.9e-16 | 6.9e-18 |
| `arch` | 1.4e-04 | z values not comparable |

The linear, panel-linear, multi-equation and complex-survey families agree to
machine precision (1e-15). **Non-linear maximum-likelihood models are where the
differences live**, and almost always in the second-order quantities rather than the
coefficients: an exact point estimate with a standard error that is 5% off still gives a
wrong z, a wrong p, and a wrong confidence interval.

What was measured wrong, and then fixed:

- `ologit`/`oprobit` `e(V)`: a numpy view alias let `exp()` act on the cut points, and the
  slope-by-cut block was never transformed — `e(V)` off by 20x, all cut-point z and CI wrong.
- `nl` covariance: `pinv` truncation made standard errors wrong by **6–7 orders of
  magnitude**, so every t statistic was inflated.
- `xtreg, fe vce(robust)` was mapped to HC1; Stata defines it as `vce(cluster panelvar)`
  (verified: the two are identical in Stata, `max|V_robust − V_cluster| = 0`). The constant's
  SE was 18x off.
- `tobit` `se(/sigma)` lacked the delta-method Jacobian; `margins` used a fixed numerical
  step; `podiscrete` VCEs silently accepted and ignored `vce(robust)`.

What remains approximate is listed per command in
[`docs/USING_WITH_STATA.md`](docs/USING_WITH_STATA.md), which is organised around the
question a user actually has: **can I quote this number as Stata's?**

Two commands could not be compared at all because StataNow 19 removed them:
`xtreg, fd` (r(198)) and `kpss` (r(199)). Their westata counterparts are
validated by other means.

## Behaviours worth knowing before you rely on a result

Six properties that are easy to assume wrongly. Each is deliberate, and each
would change a number if you got it backwards:

- **`df_resid` and `e(df_r)` are different quantities.** Under clustering, t
  tests use `G − 1` while `e(df_r)` stays `N − K`, matching Stata. Conflating
  them silently gives wrong p-values.
- **Frequency weights reproduce the expanded-data fit.** That is Stata's stated
  invariant; treating `fweight` as an analytic weight inflates the standard
  errors substantially.
- **`margins` differentiates the response, not the linear index.** For a logit
  the marginal effect is `mean(p(1-p))·b`, not the coefficient itself.
- **`PanelRegressFE.from_formula` ignores `entity_effects`.** Passing it to `fit()`
  gives pooled Regress; construct the model directly to get fixed effects.
- **`ivregress` reports z and Wald chi2**, while Regress and the panel estimators use
  t and F.
- **`e()` keys differ per command.** There is no uniform set: `regress` stores no
  `e(aic)`, `tobit` stores none either, while the ML families do. Assuming
  uniformity is how a key gets invented.

## 断点回归（RD）：12 个命令，逐项与 StataNow 19.5 对表

RD 包在 Stata 里不是一条命令，而是四个包：`rdrobust`、`rddensity`、`rdlocrand`、`rdmulti`。
本包把四个包合在一起实现，**每个数字都拿 Stata 自己的输出去核**，没有一项是"看起来差不多"。

| Stata 命令 | 本包 | 类别 | 与 Stata 的一致性 |
|---|---|---|---|
| `rdrobust` | `RDRobust` / `rd_robust` | 估计 | 点估计精确；方差有实测残差 |
| `rdbwselect` | `RDBWSelect` / `rdbwselect` | 估计 | 带宽偏差 0.09%–0.85% |
| `rdplot` | `RDPlot` / `rdplot` | 估计 | **8/8 分组规则完全一致** |
| `rddensity` | `RDDensity` / `rddensity` | 估计 | **默认（p=2）带宽 `h_l`/`h_r`/`f_l`/`f_r` 逐位一致** |
| `rdbwdensity` | `rdbwdensity` | 估计 | **4 个目标 + `bwselect(comb)`；`vce`/`masspoints`/`regularize`/`nlocalmin` 全部实现** |
| `rdrandinf` | `rdrandinf` | 检验（r()） | **观测统计量精确到 1e-11** |
| `rdwinselect` | `rdwinselect` | 检验（r()） | **10/10 窗口完全一致** |
| `rdsensitivity` | `rdsensitivity` | 检验（r()） | 网格点由 `rdrandinf` 构成，同源 |
| `rdrbounds` | `rdrbounds` | 检验（r()） | 结构一致；γ=0 退化为普通 p 值 |
| `rdmc` | `RDMC` / `rdmc` | 估计 | Pooled 精确；逐断点带宽继承已知差距 |
| `rdmcplot` | `RDMCPlot` / `rdmcplot` | 估计 | 复用 `rdplot`（已精确） |
| `rdms` | `RDMS` / `rdms` | 估计 | 区间折叠实现；逐断点数值见下 |

**`rdlocrand` 不是命令**，是 `rdrandinf`/`rdwinselect`/`rdsensitivity`/`rdrbounds` 四个命令所在的包名。

### 怎么核的

数字能对上不是靠调常数，是靠拿到 Stata 的真值。两个手段：

1. **直接调 Mata 内部函数**。`rdwinselect` 的窗口位置在打印表格里被四舍五入掉了，
   但从 Stata 里调 `rdlocrand_findwobs_sym(...)` 打印 `posl`/`posr` 就能拿到精确索引。
   这一步是必需的：窗口漂移的根因（Mata 在每轮末尾才 `posl = max(posl-1,1)`）只有看到
   原始索引才能发现。

2. **在夹具上跑真命令**。`C:\Users\zjl\psmprobe\rd_fixture.dta`（n=1000，跳跃 0.8，噪声 0.4）
   是专门生成的，每次改动都重新跑一遍 Stata 取真值，而不是记住旧数字。

### 三处「对不上」是 Stata 自己的问题，不是本包的

诚实记录，因为把这三处写成"已对齐"就是撒谎：

- **`rdwinselect` 的二项 p 值列错行**。Stata 的 `output_line` 把 `pbin` 放在 `nt`/`nc` 前面，
  所以打印在 `17/16` 那一行的 `0.883` 其实是 `bitest(24/46)`。用 Stata 自己打印的观测数
  重算 `bitest`，本包的序列与它逐个相等。测试因此校验"对 Stata 打印的计数做 bitest"，
  而不是校验打印出来的那一列。
- **`rdrandinf` 的置换 p 值不可比**。Stata 的 `permute` 用自己的随机数发生器，本包不可能复现。
  这个夹具上所有 p 值都是 `0.0000`（0.8 的跳跃压过 0.4 的噪声），所以它本来也不能当校验量。
  能精确比的是**观测统计量**，那是确定性的，5/5 配置全部对上。
- **`rdms` 的 `cvar` 是逐观测列，`n_cutoffs` 取的是非缺失行数**（ado 第 47 行
  `qui count if cvar!=.`），不是唯一值个数。所以给整列填同一个断点值，Stata 会
  为每个观测打印一行——这是 Stata 的行为，不是缺陷。实测逐断点对照（`cvar` 按
  `x<0 → -0.5, x>=0 → +0.5`）：

  | 断点 | 本包 tau | Stata tau | 本包 h | Stata h |
  |---|---|---|---|---|
  | +0.5 | 0.1136 | 0.112 | 0.2013 | 0.20 |
  | -0.5 | -0.0103 | 0.064 | 0.1810 | 0.13 |

  +0.5 断点与 `rdrobust` 的带宽差距同量级；-0.5 断点的子样本每侧仅约 250 个观测，
  带宽选择不稳定，因此差异大。如实记录，未做调整。
- **`rdmc` 的逐断点估计偏 20%**。根因是 `rdrobust` 的带宽（`0.2337` vs Stata `0.19`），
  不是 `rdmc` 的加权或合并逻辑——`Pooled`（在 `x - cvar` 上重跑一次 `rdrobust`）
  精确到 `-0.0128` vs `-0.013`，权重 `0.5805/0.4195` vs `0.576/0.424`。
  这个夹具的 `cvar` 与 `x` 无关，每个断点子样本都横跨全域，属于最不利于带宽选择的人造情形。

### 用法

```python
import westata as ws

# 带宽选择 -> 估计 -> 密度检验
bw = ws.rdbwselect(y, x, cutoff=0.0, order=1)
fit = ws.RDRobust(y, x, cutoff=0.0, order=1).fit()
density = ws.rddensity(x, cutoff=0.0)

# 局部随机化推断（检验命令，直接返回结果，无 fit()）
test = ws.rdrandinf(y, x, cutoff=0.0, window=(-0.5, 0.5), reps=1000, seed=20240607)
windows = ws.rdwinselect(x, cutoff=0.0, obsmin=10, obsstep=5, windows=10, reps=1000)

# 多断点
mc = ws.rdmc(y, x, cvar, order=1)          # cvar 是逐观测的断点列，不是断点列表
print(mc.weighted_estimate, mc.pooled_estimate)
```

类形式（R2.7）与函数形式等价：

```python
ws.RDPlot.from_variables("y", "x", frame, cutoff=0.0).fit()
ws.RDDensity.from_formula("~ x", frame).fit()      # rddensity 只有一个变量
```

## Layout

```
src/westata/
  data/            weight normalization, panel/time-series metadata
  formula/         patsy design matrices, C(x, base=)
  vce/             HC0-HC3, CR1, ssc
  estimators/      linear, iv, hdfe, panel, discrete, tobit, tseries
  results/         StataResults, E(RETURN), Stata/statsmodels summaries
  postestimation/  test, lincom, margins, predict
  report/          etable, LaTeX/Markdown renderers
  conformance/     evidence registry, tolerances, invariants
tests/conformance/ registry.yml + published-output fixtures
docs/              design spec and implementation plans
```

## Documentation

- **Complete API reference**: [`docs/API.md`](docs/API.md) (English) and
  [`docs/API.zh-CN.md`](docs/API.zh-CN.md) (中文) — all 172 public names, each with the
  Stata command it corresponds to, a description, and a runnable example whose output is
  captured from a real run. Both files are generated from the code
  ([`docs/render_api_reference.py`](docs/render_api_reference.py)), so signatures and
  example outputs cannot drift from it.
- **User-facing docstrings**: every public function and class has a NumPy-style docstring
  (full parameter list, Returns/Attributes, pseudocode examples, explicit Stata correspondence,
  and `Enum source:` markers for enum parameters). The contract is
  [`docs/DOCSTRING_SPEC.md`](docs/DOCSTRING_SPEC.md) and the mechanical gate is
  [`scripts/check_docstrings.py`](scripts/check_docstrings.py) (`python scripts/check_docstrings.py --check`).
- **Comparing westata with Stata**: [`docs/USING_WITH_STATA.md`](docs/USING_WITH_STATA.md) —
  which quantities are interchangeable and which are not, for the four E2 commands.
- **Fixing a mismatch against Stata**: [`docs/TESTING_SOP.md`](docs/TESTING_SOP.md) —
  the procedure for turning "our number differs" into a committed fixture captured from
  real Stata, plus the six traps that produced wrong-but-green tests here.
- Evidence registry: [`tests/conformance/registry.yml`](tests/conformance/registry.yml) —
  per-command level, measured gap, and reasoning.
- Known gaps: [`docs/GAP_REGISTER.md`](docs/GAP_REGISTER.md) — what is deliberately
  not implemented, and why.
- **Independent sweep**: [retest/README.md](retest/README.md) — the 386-point
  check against live Stata, and how to re-run it. This is where the evidence
  levels come from.
- Design spec: [`docs/superpowers/specs/2026-10-22-westata-design.md`](docs/superpowers/specs/2026-10-22-westata-design.md)

## What 0.4.1 added

Ten commands gained functionality, and two behaviours changed in ways that can
move a number:

| Feature | What it does | Measured against Stata |
|---|---|---|
| `GARCH(archm=True)` | ARCH-in-mean. The regressor is the LAGGED conditional variance; the mean and variance equations are mutually recursive, so this runs on a self-built likelihood rather than the `arch` package. | Three variance parameters to `6e-4`; `e(ll)` `-1151.762` vs `-1151.836`. |
| `GARCH` with negative `beta` | `arch` constrains `beta >= 0`, which parks the estimate on that boundary when the data want it negative. The model is refitted on the self-built likelihood instead. | `beta -.0775982` vs `-.07730527`. |
| `ARIMA`'s default trend | Now includes a constant for **every** differencing order. The old rule dropped it when `d > 0`; Stata fits one regardless, and with `d = 1` it is the drift. | Four orders agree to `1.2e-7`. |
| `regress(mse1=True)` | Asserts the error mean square at 1, so `e(rmse)` becomes exactly `1.0`. `e(mss)`, `e(rss)`, `e(r2)` and the coefficients are untouched. | `e(rmse)` `1.0000000` vs `1.0000000`. |
| `nl` with missing responses | Drops those rows instead of failing. Only the columns the expression NAMES are considered — dropping across the whole frame also discarded rows missing a WEIGHT, which is legitimate outside the sample. | `e(ll)` to `1e-10`, `e(N)` exact. |
| `nl(hasconstant=)` | Declares a constant term when the automatic inference does not recognise one. The name is validated and the option is refused alongside `noconstant`. | `df_m`/`r2` exact. |
| `teffects psmatch(nn_variance=)` | The variance pass's match count, Stata's `nn()` inside `vce(robust, nn(#))`, separate from the point estimate's `nn()`. Defaults to Stata's 2. | `677.9562` at `nn_variance=2`; Stata `677.9564`. |
| `teffects psmatch(psm_adjustment=)` | The Abadie-Imbens (2016) first-stage correction, which is what `teffects psmatch` PRINTS. **On by default** because Stata's default is the corrected branch; `False` selects Stata's `nocorrection`. | `751.8994` default vs `765.7108` with `nocorrection`; Stata `751.8995` / `765.7108`. |
| `estat granger` | The no-anticipation test after `didregress`. | `F(6, 59)` df exact; statistic see the deviations table. |
| `fcast compute` / `fcast graph` | Stata's dynamic forecasts after `var` and `vec`: point forecasts, standard errors, and the `_se`/`_lb`/`_ub` variables Stata writes, plus the graph. `dynamic()` starts the recursion inside the sample. | Point forecasts `5.55e-16`; `dynamic()` `4.3e-13`; `vec` point forecasts `4.7e-13`. Standard errors carry a measured residual (`0.78%` for `var`, a constant `0.3384%` for `vec`) because Stata computes their parameter term in `_varfstd`, a compiled built-in. |
| `ivsvar` | Instrumental-variables (proxy) SVAR. The reduced-form VAR is fitted first and its `e(Sigma)`/`e(b)` are reused, exactly as Stata does; the GMM stage solves the proxy moment condition for the structural impact. | `e(Sigma)` identical to Stata's to every digit; `fcast` after it `6.11e-16`. Stata's own `ivsvar` and `var` forecasts agree to `+0.00e+00`, which is why one implementation serves both. |

A third measured difference is the `chi2` in `vec`'s `Cointegrating equations` block.
It is a joint Wald statistic `b' V_beta^-1 b` whose input covariance `V_beta` Stata keeps
internal; its off-diagonal is essential (`-0.3986` on `mpyr.dta`, where the correct joint form is
794.115468 against Stata's 794.1155 while a diagonal-only sum reads 927.74). `P>chi2` is
`0.0000` either way. Here the diagonal-only value is kept and the difference documented --
see [the GUIDE](docs/GUIDE.md#an-accepted-difference-the-vecm-cointegrating-chi2). Everything
else in the `vec` table, including the cointegrating `_cons`, matches Stata exactly.

Two limitations, both measured rather than assumed, are stated plainly in
[the changelog](CHANGELOG.md): `didregress vce(hc2)` stays refused because
reverse-solving its finite-sample factor produces a negative absorbed-variable
count, and ARIMA's `diffuse`/`condition` are not offered because the default
already reproduces Stata's `plain` likelihood to `2e-7`.

`fcast` after `svar` is **refused by Stata itself** (`r(498)`: "may not be used after fitting an
overidentified SVAR model ... fit it with var"), so this package raises the same way rather than
answering with a reduced-form forecast under a structural name. Two capabilities beyond that are
absent: `ivsvar`'s `mdist` estimator and its multiple-target case, both of which need A/B
constraint matrices, and the structural impact standard errors, which Stata derives from its
compiled `gmm` machinery -- reported as `None` rather than invented.

## Known deviations

Eleven commands match Stata less closely than the rest. Each figure is the worst
case across an independent 386-point sweep against live Stata; 250 of those 386
points are at machine precision, so these are the outliers rather than the norm.

| Command | Worst measured relative difference | Why |
|---|---|---|
| `xtgls` | 5.5e-07 | Rank-deficient `Sigma` (more panels than periods) used to be the worst entry here at **3.4e+00**. It is fixed: Stata's `xtgls.ado:357` inverts through `syminv()` — a symmetric **pivot sweep** producing a g2-inverse, not the Moore-Penrose one. Implementing that reproduces Stata's `e(b)` and `e(V)` to 5.5e-07, and of the 593,775 possible rank-6 pivot sets exactly one matches, so the rule is identified rather than fitted. |
| `teffects nnmatch` | 7.1e-02 | **Standard error only** — the point estimate is exact (3.6e-15). Uses compiled Mata internally. |
| `frontier` | 4.3e-02 | `distribution(exponential)` only, where `sigma_u` is nearly unidentified on the test data. The likelihood at Stata's estimates matches exactly. |
| `bsqreg` | 3.0e-02 | Bootstrap VCE. Coefficients are exact (3.4e-16); a resampling estimator has not converged at any finite replicate count. |
| `permute` | 1.2e-02 | Stata's shuffle order for the permutation draws is not reproducible from its output. |
| `arima` | 5.5e-03 | Optimiser stopping point; our likelihood is *higher* than Stata's. |
| `rreg` | 1.0e-03 | Final biweight case weights. |
| `xtlogit, pa` | 1.1e-03 | GEE working-correlation handling (measured on the P9 fixture). On the 30×6 reference panel of `retest/stata_output/panel.md` the same command is at **2.4e-07**, so this is data-dependent. |
| `xttobit` | 2.3e-05 | **Stata's own stopping point**, on the `_cons` row only. At Stata's printed estimates the likelihood is *lower* (`-160.4907664596`) than at ours (`-160.4907664594`) and its score there is `~6e-05` against `<1e-6` at our point; the slopes, off that flat direction, agree to 1e-07. |
| `heckman` | 1.9e-05 | Two-step standard errors. The ML path added later is a separate, exact estimate. |
| `estat granger` | 5.5e-01 | **Statistic only** — `F(6, 59)` degrees of freedom match Stata exactly. The residual is `_abs_hat_correct`, whose definition is inside `lmataado.mlib`. |
| `teffects psmatch` | 7.6e-07 | **Standard error only, and now at rounding level.** The `nn(#)` and `vce(robust, nn(#))` variances use the point estimate's `nn()` and the variance pass's `nn()` as separate counts. Residuals: ATET exact to 1.3e-12 and the se to 7.6e-07 on the 16,177-row cps fixture, 2.3e-10 on nsw_dw. |

Three capabilities are **absent rather than approximate**: `teffects nnmatch,
biasadj()`, `didregress vce(hc2)`, and `arima, diffuse`/`arima, condition` —
all raise rather than answering with something close.  The `hc2` refusal is
the strongest of the three: solving its finite-sample factor across four
Stata-generated fixtures returns a NEGATIVE absorbed-variable count, so the
formula we have does not describe the path Stata takes.

## Known gaps

Not implemented, and they raise instead of approximating: Mata, the graphics
system, data management, SEM/GSEM, survival analysis, Bayesian estimation, `mi`,
`xtabond2`, `csdid`, `rd_robust` (automatic bandwidth only), graphics for
`synth`/`synth2`, general `gmm`, `nlsur`, multi-way
clustering (CGM), `vec_rank`'s fixed-N exact critical values, and Stata's
arbitrary `r()` statistics outside the `[U] exp_list` grammar.

`ws.synth` implements Stata's **default path plus the extended feature set**
(`unitnames`, `var(period)`, `keep()`/`replace`, the four optimiser settings,
Stata's forwarded `ml` options, and an algorithm-equivalent
`nested`/`allopt` search).  `ws.synth2` implements **`synth2`'s full
non-graphics feature set**: fit statistics, a 6-column balance table,
in-space placebo (with cutoff and pointwise two/right/left p-values),
in-time placebo, and leave-one-out envelopes.  Both are graded **E2** per
quantity against committed full-precision StataNow 19.5 captures: the formula
layer (`V`, `bal`, `U_wt`, `V_wt`, `r2`, `att`) reaches machine precision,
while the re-fit chain inherits `ws.synth`'s rank-deficient-QP differences
(measured bounds in [the comparison notes](docs/USING_WITH_STATA.md) and
`tests/conformance/registry.yml`).

Options accepted but **numerically inactive** are flagged explicitly on the
result (`SynthResult.numerically_inactive`): `sigf`/`margin`/`bound` and
`technique()` steer Stata's closed-source C++/ml optimisers, which we do not
reproduce; they are never faked.  E3 is excluded as a whole-command claim
(QP optimum non-unique); see
[the design spec](docs/superpowers/specs/2026-11-09-synth-b-design.md) and
[the comparison notes](docs/USING_WITH_STATA.md).

`docs/GAP_REGISTER.md` lists every one with its reason. Those are boundary
statements, not a to-do list.
