# westata 使用指南

`westata` 用 Python 重实现了一批 Stata 估计命令，API 沿用 statsmodels 风格，并把每一条命令的
结果与真实 Stata 逐值比对。它回答一个问题：**同一份数据，在 Python 里跑出来的数字，和 Stata
打印出来的是不是一样？**

答案是量出来的，不是声称的。本指南里的每一个对照，都是把**同一个数据数组**分别送进两个程序，
取系数与标准误的最大相对偏差，全双精度——不是比对打印出来的表格。

## 你会得到什么

- **statsmodels 形态的 API。** `Model.from_formula(...).fit()` 返回带 `params`、`bse`、
  `pvalues`、`conf_int()`、`cov_params()`、`summary()` 的对象。
- **Stata 口径的数值。** 小样本修正、权重语义、因子变量编码、自由度与自由度拆分，按对应
  手册条目实现。
- **每条命令一个证据等级**，存在 `tests/conformance/registry.yml`：**E3** 表示在独立复测覆盖的
  每次调用上都全精度一致；**E2** 表示有真实但有界的差异；**E1** 表示某处偏离或未被覆盖。
- **可重跑的验证。** `retest/` 对真实 Stata 重跑对照；`tests/` 重放已入库的捕获结果，
  不需要授权。
- **完整的文档字符串。** 每个公开函数与类都有 NumPy 风格文档字符串：完整参数列表、
  返回值/属性、伪代码例子、明确的 Stata 命令对应，以及枚举参数的 `Enum source:` 标记。
  规范见 [`DOCSTRING_SPEC.md`](DOCSTRING_SPEC.md)，可用 `python scripts/check_docstrings.py --check` 机械检查。

当前注册表共 95 条：**54 E3 / 26 E2 / 15 E1**。

## 安装

`westata` 已发布到 PyPI：

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install westata
```

Linux 或 macOS 上把第二行换成 `./.venv/bin/python -m pip install westata`。

Python ≥ 3.10。`numpy`、`pandas`、`scipy`、`statsmodels`、`patsy`、`pyfixest`、`linearmodels`、
`pyyaml` 会自动装好——**后三个不装就无法 import**。

`arch` 可选，只有 GARCH 与 Phillips–Perron 需要：

```bash
.venv/Scripts/python.exe -m pip install "westata[arch]"
```

要改库本身，克隆后以可编辑模式安装并带上测试依赖；测试不需要 Stata 授权，重放已入库的捕获结果：

```bash
git clone https://github.com/bigchill-z/westata.git
cd westata
.venv/Scripts/python.exe -m pip install -e ".[test]"
.venv/Scripts/python.exe -m pytest -q
```

## API 的形态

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

每个估计器都是三步：`from_formula(...)` 建模型，`.fit()` 估计，结果对象带常规访问器。
Stata 里的命令行选项变成关键字参数：

```python
# Stata:  regress price weight mpg, vce(robust)
ws.Regress.from_formula("price ~ weight + mpg", df).fit(cov_type="HC1")

# Stata:  regress price weight mpg, vce(cluster foreign)
ws.Regress.from_formula("price ~ weight + mpg", df).fit(
    cov_type="cluster", cov_kwds={"groups": df["foreign"]},
)

# Stata:  regress price weight mpg [aweight=w]
# weights 与 weight_type 是 from_formula 的参数，不是 fit 的。
weighted = df.assign(w=abs(pd.Series(range(len(df)), dtype=float) % 7 + 1))
ws.Regress.from_formula(
    "price ~ weight + mpg", weighted, weights=weighted["w"], weight_type="aweight",
).fit()
```

## 按族分类的命令

### 线性回归与工具变量

| Stata | westata |
|---|---|
| `regress` | `Regress`（加权用 `weights=`）|
| `ivregress 2sls` / `liml` / `gmm` | `IV2SLS`、`IVLIML`、`IVGMM` |
| `eivreg` | `ErrorsInVariablesRegress` |
| `reghdfe` | `RegressHighDimFixedEffects`（后端 `pyfixest`）|
| `areg` | `Areg`（独立命令，必填 `absorb=`，报告 `_cons`）|
| `nl` | `Nl` |

```python
sim = pd.read_csv("docs/data/sim.csv")
ws.IV2SLS.from_formula("y_iv ~ w + [x_endog ~ z1 + z2]", sim).fit()
```



**`xtreg, re` 的 `e(rmse)` 从何而来**

`e(rmse)` 与 `e(sigma_e)` 是**两个不同的量**，且都不是随机效应模型自身残差的 rmse：

| 标量 | 来源 |
|---|---|
| `e(sigma_e)` | within 回归的 rmse，`sqrt(sse/df_t)`（`xtreg_re.ado:128`）|
| `e(rmse)` | 对 quasi-demeaned 数据用完整设计跑的**第二次** `_regress`（`xtreg_re.ado:298`）|

第二次拟合把每个右侧变量去均值为 `x - theta*mean_i(x)`，**保留年份虚拟变量**，追加
`cons = 1 - theta`，并在 `hascons` 下运行。若从该去均值回归中拿掉年份虚拟变量，会得到
`10096.69` 而不是 `9570.04`——这正是 westata 算错五个版本的陷阱。对 `y ~ k1 + C(year)`，
两者现在逐位一致：

```python
pdata = df.head(72).copy()
pdata["firm"] = (pdata.index // 6) + 1
pdata["year"] = (pdata.index % 6) + 1
fit = ws.PanelRegressRE.from_formula("price ~ mpg + weight", pdata, entity="firm", time="year").fit()
print(fit.e["rmse"], fit.e["sigma_e"])
```


**描述面板：`panel_set`、`panel_describe` 与 `panel_summarize`**

`panel_set` 校验「实体×时间」能否唯一标识观测，并打印 Stata 的形态信息，包括面板是否强平衡、是否有实体
跳过了某一期：

```python
ws.panel_set(pdata, entity="firm", time="year")
# Panel variable: pid (strongly balanced)
#  Time variable: year, 1970 to 1986
#          Delta: 1 unit
```

`panel_describe` 进一步给出实体与时间范围及 `n`/`T`、`Delta` 与 `Span`、各实体观测数的分布，以及观测模式表
——其中 `1` 表示该期存在、`.` 表示缺失：

```python
ws.panel_describe(pdata, entity="firm", time="year")
```

`panel_summarize` 把每个变量拆成 overall / between / within 三个成分。有三处容易弄错，均已实测确认：

* within 标准差就是离差（deviation）的样本标准差（`ddof=1`）；若再乘 `sqrt(T/(T-1))`（别处使用的
  尺度还原）会得到不同的数；
* within 的 min/max 是离差加回**总均值**后的值，不是原始离差；
* 行标签在 8 列内左对齐，因此 `within` 带两个尾随空格、`between` 只带一个。

```python
ws.panel_summarize(pdata, ["price", "mpg"], entity="firm", time="year")
```

三者都会在列不存在、或「实体×时间」无法唯一标识观测时抛出 `ConsistencyError`，而不是在有重复键的
数据上静默估计。

### 面板

| Stata | westata |
|---|---|
| `xtreg, fe` / `re` / `be` / `fd` | `PanelRegressFE`、`PanelRegressRE`、`PanelRegressBE`、`PanelRegressFD` |
| `xtlogit, fe` / `re` / `pa` | `PanelLogit(method=...)` |
| `xtpoisson` | `PanelPoisson` |
| `xtnbreg` | `PanelNbRegress` |
| `xttobit` | `PanelTobit` |
| `xtgls` | `PanelGls` |
| `xtpcse` | `PanelPcse` |
| `xtabond` | `PanelAbond` |
| `xtivreg` | `PanelIVRegress` |

```python
panel = pd.read_csv("docs/data/panel.csv")
ws.PanelRegressFE.from_formula("y ~ x1 + x2", panel, entity="firm", time="year").fit()
ws.PanelLogit.from_formula("binary ~ x1 + x2", panel, entity="firm", time="year",
                        method="fe").fit()
```

### 离散选择与计数

| Stata | westata |
|---|---|
| `logit` / `probit` | `Logit`、`Probit` |
| `ologit` / `oprobit` | `OrderedLogit`、`OrderedProbit` |
| `poisson` | `Poisson` |
| `nbreg` / `nbreg, dispersion(constant)` | `NegativeBinomial`、`NegativeBinomialNB1` |
| `ztp` / `ztnb` | `ZeroInflatedPoisson`、`ZeroInflatedNegativeBinomial` |
| `tnbreg` | `TruncatedNegativeBinomial` |

**优势比：`logit ..., or`**

Stata 的 `or` 输出的是指数化后的系数。westata 中对应 `summary` 的 `odds_ratio` 关键字：

```python
print(ws.Logit.from_formula("foreign ~ mpg + weight", df).fit().summary(odds_ratio=True))
```

该选项改变五处显示，但**不改变推断**：

| 项目 | 不带 `or` | 带 `or` |
|---|---|---|
| 列标题 | `Coefficient` | `Odds ratio` |
| 估计值 | `b` | `exp(b)` |
| 标准误 | `se(b)` | `exp(b) * se(b)` |
| 置信区间 | `[b ± z·se]` | 端点同样指数化 |
| 表尾 | — | `Note: _cons estimates baseline odds.` |

`z` 与 `P>|z|` **两种写法完全相同**：它们来自未变换的尺度，所以 `or` 只是显示层的改变，
不是重新检验。

原始数值也可通过属性取得——注意它**不是方法，不要加括号**：

```python
fitted = ws.Logit.from_formula("foreign ~ mpg + weight", df).fit()
fitted.odds_ratios          # pd.Series，不加括号
```

### 受限因变量

| Stata | westata |
|---|---|
| `tobit` | `Tobit` |
| `truncreg` | `TruncatedRegress` |
| `intreg` | `IntervalRegress` |
| `heckman` | `Heckman(method="twostep" 或 "ml")` |
| `etregress` | `EndogenousTreatmentRegress(method="control" 或 "ml")` |

```python
ws.Tobit.from_formula("rep78 ~ weight + length", df, lower=0).fit()
ws.Heckman.from_formula("y_sel ~ w + select(observed ~ z1 + z2)", sim).fit(method="ml")
```

**`panel_test0` —— 随机效应的 Breusch-Pagan LM 检验**

随机效应拟合之后，`ws.panel_test0(result)` 复现 Stata 的 `panel_test0`：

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

面板变量取自拟合结果自身的 `e(ivar)`，因此**无需传 `entity=`**；只在需要覆盖时才传。输出的
方程行会写出该变量名，与 Stata 一致。

**只实现了平衡面板**。非平衡面板会报错，而不是给出一个与 Stata 相差几个百分点的统计量。

**`xtreg ..., re theta` —— 输出准去均值系数**

Stata 的 `theta` 是**报告**选项，不是估计选项：它只改变打印内容，不改变估计结果。westata 里对应
`summary` 的 `theta` 关键字：

```python
re_fit = ws.PanelRegressRE.from_formula(
    "price ~ mpg + weight", panel, entity="sid", time="year"
).fit()
print(re_fit.summary(theta=True))
```

平衡面板在拟合块与系数表之间打印一行，与 Stata 完全一致：

```
theta        = .81012778
```

非平衡面板则在带横线的方框里打印各实体 theta 的五个百分位——因为此时 theta 取决于每个实体自身的
组大小，没有单一数值可报：

```
------------------- theta --------------------
  min      5%       median        95%      max
0.8150   0.8204     0.8204     0.8204   0.8204
```

不加该开关也能随时取到底层标量：`e(theta)`，或五个 `e(thta_*)` 键（两种形式互斥）。该开关对
`xtreg, fe` / `be` / `mle` **不起作用**——Stata 对它们报 `option theta not allowed`（r(198)）
——在 `style='statsmodels'` 下同样不起作用。

**`panel_overid` —— 过度识别约束的 Sargan-Hansen 检验**

Stata 的 `panel_overid` 是用户自编命令（Schaffer & Stillman），不在 base 中。随机效应拟合之后，它
检验 RE 估计量所用的额外矩条件是否成立；拒绝意味着 RE 不一致、应改用固定效应。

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

`r(j)`、`r(jdf)`、`r(jp)` 即 `result.statistic`、`result.df`、`result.pvalue`，
`to_dict()` 按 Stata 的名字给出。两点是关键，且都经过实测：

- **VCE 跟随原拟合**。同一方程在同方差 VCE 下为 `53.285`，在 `cov_type="robust"` 下为
  `221.225`——差 4 倍，不是舍入。`panel_overid.ado` 重估时会镜像 `e(vcetype)`，本实现同样如此。
- 辅助方程用**原始 `e(theta)`** 做准去均值。新增的每个回归元都是组均值恒为零的组内离差，
  不含任何组间变异；若改为重新估计方差成分，`sigma_u` 会从 `.1332` 漂到 `.0947`，
  统计量偏差 4.66。Stata 自己的 `panel_overid, noisily` 打印的就是原始 `sigma_u`/`theta`，
  固定 theta 求解才能复现。

仅实现 `xtreg, re` 分支：`xtreg, fe` 本就由 ado 拒绝，`xtivreg`/`xtivreg2`/`xthtaylor` 分支
依赖 `ivreg2` 与本包未记录的工具有集，因此报错而非近似。非平衡面板同样拒绝——它没有单一
`e(theta)`，只有五个百分位，任选其一都是在发明估计量。

**xtreg, mle 的方差成分区块**

`PanelRegressMLE` 复现 Stata 的 `xtreg ..., mle`。在系数表之下打印 `/sigma_u`、`/sigma_e` 与
`rho`，每行都带置信区间：

```python
panel = df.head(72).copy()
panel["sid"] = (panel.index // 6) + 1
panel["year"] = (panel.index % 6) + 1
res = ws.PanelRegressMLE.from_formula("price ~ mpg + weight", panel,
                                       entity="sid", time="year").fit()
print(res.summary())
```

两个 sigma 的区间建在**对数尺度**上；`rho` 的区间建在 **probit 尺度**上，因为 Stata 是用
`diparm sigma_u sigma_e, ci(probit)` 生成的。该区间**故意不对称**——在参考数据上，下界距估计值
2.23 个标准误，上界只有 1.67 个——所以看似合理的对称写法 `rho ± z·se` 是错的。

### 哪个 `cov_type` 对应 Stata 的 `, r`

稳健 VCE 的缩放因子**因命令而异**，字母 `r` 并不能唯一确定它：

| Stata | westata |
|---|---|
| `regress ..., r` | `cov_type="HC1"` |
| `ivregress ..., r` | `cov_type="HC0"` |
| `logit ... , r` / `probit ..., r` | `cov_type="robust"` |

对 ML 命令，`robust` 用 `N/(N-1)`——这正是 Stata 的做法；而 `HC1` 用 statsmodels 的
`N/(N-K)`，会把每个标准误都放大。以 titanic 加 `[fweight=freq]` 为例：

| 调用 | `se[child]` |
|---|---|
| Stata `logit ..., r` | `0.2767452` |
| `cov_type="HC1"` | `0.2770602` |
| `cov_type="robust"` | `0.2767452` |

```python
# auto.csv carries `foreign` as an indicator, so this is a runnable ML example.
print(ws.Logit.from_formula("foreign ~ mpg + weight", df).fit(cov_type="robust").summary())
```

与其猜，不如算 `Stata_se / HC0_se` 再平方：等于 `N/(N-K)` 就用 `HC1`，
等于 `N/(N-1)` 就用 `robust`，等于 `1` 就用 `HC0`。

稳健的 ML 拟合还会**改名对数似然**：Stata 打印 `Log pseudolikelihood`，
因为标准误来自拟似然的 sandwich 而非信息矩阵。

### 分位数与稳健回归

| Stata | westata |
|---|---|
| `qreg` | `QuantileRegress` |
| `sqreg` | `SimultaneousQuantileRegress` |
| `bsqreg` | `BootstrappedQuantileRegress` |
| `rreg` | `RobustRegress` |


**`varbasic` 与 `irf table`**

`varbasic` 估计 VAR 并登记脉冲响应函数。有两点会让从 `var` 过来的人意外：

* **`varbasic ..., irf` 只打印估计块。** 响应会被登记但不显示；`irf_table` 是揭示它的第二条命令，
  这正是 Stata 在 `varbasic` 与 `irf table irf` 之间的分工。
* **`lags(p)` 只保留滞后 `p` 期**，不是 `1..p` 区间。因此 `lags(2)` 只有两个系数（`L2` 与常数项），
  其响应在所有非 2 倍数步上恒为 0。

```python
vdata = df.head(40).copy()
vdata["t"] = range(1, 41)
vdata["dlny"] = np.log(vdata["price"]).diff()
fit = ws.varbasic(vdata, "dlny", lags=1, time="t")
print(fit)                 # the estimation block
print(ws.irf_table(fit))   # the responses
```

筛选交给 pandas：切好数据框再传入。`subset` 遵守包内规则（R3.4）——它在估计**之前**按
`data.loc[subset]` 施加，因此永远与预筛选数据框一致。

有一个后果值得知道：Stata 在完整时间轴上构造滞后（`_qsur.ado:54`），因此**截头**的条件在那边会多保留
一个观测。本包故意不复制这一点——样本完全由 pandas 交进来的数据框决定：

| `if year>=1985` | N | 第 1 步响应 |
|---|---|---|
| Stata | 29 | `.528017` |
| westata（切片或 `subset=`）| 28 | `.502390` |

截尾（`year<2013`）两种情况都与 Stata 一致。

**`time=` 是可选的，但它在做实事。** 不传它不改变任何数字——每个系数、信息准则与脉冲响应都相同——
只有 `Sample:` 行会退化为 `(not recorded)`。它换来的是**时间轴**，而时间轴决定滞后是否有定义：

* 滞后按时间轴取，不按行位置取。数据中间有缺口时，前一期不存在的行不能进入样本，Stata 会把它写在表头上：

  | `gdp_china.dta` 删掉 `year == 1989` | Sample 行 | N |
  |---|---|---|
  | Stata | `Sample: 1980 thru 2013, but with a gap` | 32 |
  | westata（传 `time=`）| 逐字节相同 | 32 |
  | westata（不传 `time=`）| `Sample: (not recorded)`，滞后按行位移 | 33 |

  多出来的第 33 行不是白捡的观测：它把 1990 配上 1988——**换了整整一年**——并把 `L1` 推离 Stata
  的 `.5016988`。只要数据框可能有缺口就请传 `time=`；不传，这个对齐责任就落在调用方身上。

* 它还把三种静默失效变成拒绝，与 `tsset` 一致：`time` 指向不存在的列、时间列含缺失值、周期重复。

置信区间为 delta 法区间，使用 Stata 的 `/T` 协方差归一化；数字格式为 Stata 的 `%10.0g`——
小于 `1e-5` 时改用科学计数法。


**`var` 的 `Sample:` 行（日期型时间轴）**

`var` 打印的是 `tsset` 的真实期间值，`datetime64` 列按 Stata `%t?` 格式输出：

| 轴间距 | 标签 |
|---|---|
| 年度 | `1981` |
| 季度 | `1990q2` |
| 月度 | `1990m2` |
| 周度 | `1990w2` |
| 半年 | `1990h2` |
| 日度 | `02jan1990` |

频率由轴上最小步长**推断**，因为 pandas 不保存 Stata 的格式；间距匹配不上任何一种时退回日历
日期——那是无论间距如何都成立的唯一标签。数值型轴保留其数值（`1981`；`1981.5` 仍是小数）。

```python
# `df` is this guide's auto.csv; any two series plus a date axis work.
# DELIBERATELY SEPARATE NAMES: this block must not touch `vdata`/`fit`, which later blocks in
# this guide build on and then reuse.
label_demo = df.dropna(subset=["price", "mpg"]).copy()
label_demo["quarter"] = pd.date_range("1961-04-01", periods=len(label_demo), freq="QS")
label_fit = ws.VAR(label_demo[["price", "mpg"]], lags=1, time=label_demo["quarter"]).fit()
# Sample: 1961q2 thru ...             Number of obs = ...
```

不传 `time=` 时打印行号——这是诚实的回退，而不是编造日期。

**绘制脉冲响应：`irf_table(...).plot()`**

`varbasic` 登记脉冲响应，`irf_table` 将其列成表，`plot()` 则绘制成图。每个 (impulse, response)
组合一个面板，delta 法置信带填充在曲线之后。

```python
fit = ws.varbasic(vdata, "dlny", lags=1, time="t")
ws.irf_table(fit).plot()                    # 单个组合
ws.irf_table(fit, all=True).plot()          # 全部组合，各占一个面板
```

`matplotlib` 在方法内部才导入，因此不绘图就不需要它。用 `pip install "westata[plot]"` 安装；
缺失时该调用会抛出 `ImportError` 并指出这个 extra。

常用参数：`ax=` 画入已有坐标轴，`show_ci=False` 只画曲线，`markers=True`、`grid=False`、
`figsize=(w, h)`；其余关键字会转发给 `Axes.plot`。

**绘制稳定性：`var_stable(...).plot()`**

`var_stable, graph` 把**伴随矩阵**的特征值画在复平面上——横轴实部、纵轴虚部，背后是单位圆。
`var_stable(...).plot()` 就是那张图。

```python
# 本指南的 df 是 auto.csv；任意两列都可以。
fit = ws.VAR(df[["price", "mpg"]], lags=2).fit()
ws.var_stable(fit).plot()                       # 单位圆 + 点
ws.var_stable(fit).plot(labels=True)            # 标注模
ws.var_stable(fit).plot(labels="distance")      # Stata 的 `dlabel`：1 - |特征值|
```

| | |
|---|---|
| 点数 | 伴随矩阵每个根一个，因此二元 VAR(2) 有**四个** |
| 稳定性 | 点在圆**内**即稳定；在圆上或圆外则不稳定 |
| 标签 | `True` = 模（`modlabel`）、`"distance"` = `1 - 模`（`dlabel`）、或格式字符串 |
| 其他 | `ax=`、`figsize=`、`title=`、`grid=`、`unit_circle=False`；其余关键字转发给 `Axes.scatter` |

标签沿半径方向放置，两个根几乎重合时竖直错开——参考数据里两个实根为 `.82182` 与 `.7970223`，
只差 `0.025`，朴素的偏移会把它们印在一起。与 `irf_table().plot()` 一样，`matplotlib` 是可选的，
在方法内部才导入。


**回归诊断图：`rvf_table(res).plot()` 等**

Stata 为 `regress` 提供七个绘图命令。这里每一个都实现为 `*_table(result)` 构造器，由 `.plot()`
绘制，因此数值仍可通过 `.to_frame()` 检查，绘图保持可选：

```python
fit = ws.Regress.from_formula("price ~ mpg + weight", vdata).fit()
ws.rvf_table(fit).plot()          # rvfplot      残差对拟合值
ws.rvp_table(fit, "mpg").plot()   # rvpplot mpg  残差对单个预测变量
ws.av_table(fit, "mpg").plot()    # avplot mpg   偏回归杠杆图
ws.avplots_table(fit).plot()      # avplots      全部偏回归图合于一张
ws.cpr_table(fit, "mpg").plot()   # cprplot mpg  分量加残差
ws.acpr_table(fit, "mpg").plot()  # acprplot mpg 增广分量加残差
ws.lvr2_table(fit).plot()         # lvr2plot     杠杆对残差平方
```

`varstable_table(res).plot()` 与 `varstable(res)` 并存，使所有绘图入口形式一致。

七个方法都支持 `ax=` 画入已有坐标轴，以及 `figsize=`、`title=`、`grid=`。散点参数会转发给
`Axes.scatter`。`cpr_table` 与 `acpr_table` 还支持 `lowess=True` 叠加 LOWESS 平滑，对应 Stata 的同名选项。

`matplotlib` 在绘制方法内部导入，因此仍是可选依赖：`pip install "westata[plot]"`。


**自相关图：`ac_table(series).plot()` 与 `pac_table(series).plot()`**

Stata 的 `ac` 与 `pac` 绘制带置信带的相关图；二者都不返回数据，因此这里先暴露数值，绘图为独立步骤：

```python
ws.ac_table(vdata["price"], lags=16).plot()    # ac   自相关
ws.pac_table(vdata["price"], lags=16).plot()   # pac  偏自相关
```

两者都支持 `lags=`（Stata 默认为 `min(n//2 - 2, 40)`）、`level=`（用**分数** `0.95`，Stata 写作
`level(95)`）、宽表输入时的 `column=`，以及 `ax=`/`figsize=`/`title=`/`grid=`。`to_frame()`
返回 `lag`、系数与置信带两侧。

两条置信带**性质不同**，图上一眼可辨：`ac` 用 **Bartlett 公式**（MA(q)），
`sqrt((1 + 2*rho_1^2 + ... + 2*rho_{k-1}^2)/n)`，随滞后**变宽**；`pac` 用恒定的 `1/sqrt(n)`，
因此**保持水平**。

关于 `pac` 的要点：它**不是** Yule-Walker 递推。递推在 lag 1 给出 `.42822423`，而 Stata 是
`.42937017`；Stata 取的是「序列对常数项加前 *k* 期滞后」的 OLS 回归的最后一个系数，只有带上
常数项才能复现全部 12 个滞后值。

### 方程组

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

### 因果推断

| Stata | westata |
|---|---|
| `teffects nnmatch` / `ra` / `ipw` / `aipw` | `NearestNeighbourMatching`、`RegressionAdjustment`、`IPW`、`AIPW` |
| `teffects nnmatch ..., atet` / `caliper()` | `treatment_effects_nnmatch(...)` —— 函数形式另带 `caliper` 与 `tie_tolerance` |
| `teffects psmatch ..., atet` | `treatment_effects_psmatch(...)` |
| `tebalance summarize` | `treatment_balance_summarize(...)` |
| `didregress` / `xtdidregress` | `DIDRegress`、`PanelDIDRegress` |
| `rcm` | `rcm(...)` —— 需要与 Stata 一致的结果请传 `selected=` |
| `synth`（默认路径） | `synth(...)` —— 六个 `e()` 矩阵，证据等级 E2 |

两个匹配估计量都采用 Stata 的并列（tie）规则：第 k 小距离上的**所有**对照都算匹配，而不只取
第一个。数值能否对上完全取决于这条规则——参考数据上 185 个处理组个体中有 47 个存在并列。
**标准误未复现**（AI 稳健与 sandwich 形式在编译代码中），因此 `se`/`z`/`p`/`ci` 返回 `NaN`
而不是一个看似合理的猜测值。

```python
d = df.dropna(subset=["price", "mpg", "weight"]).copy()
d["treat"] = (d["foreign"] > 0).astype(int)
ws.treatment_effects_nnmatch(d["price"], d["treat"], d[["mpg", "weight"]], nneighbor=2)
ws.treatment_balance_summarize(d["treat"], d[["mpg", "weight"]], names=["mpg", "weight"])
```

### 时间序列

| Stata | westata |
|---|---|
| `arima` | `ARIMA` |
| `arch` / `garch` | `GARCH`（需要 `arch`）|
| 单位根检验 | `unitroot(test=...)`、`PanelUnitroot` |
| `vec_rank` | `vec_rank(...)` —— 含 `lags(1)` |
| `var_select_order` / `var_lmar` / `var_stable` / `var_wle` | `var_select_order`、`var_lmar`、`var_stable`、`var_wle`（`var_stable(...).plot()` 对应 `var_stable, graph`） |
| `vec_lmar` / `vec_stable` | `vec_lmar`、`vec_stable` |
| `var_granger` | `var_granger(fitted)` |
| `prais` | `Prais.from_formula(formula, data)` / `prais(frame, formula)` |
| `newey_west` | `Newey.from_formula(formula, data, lag=...)` / `newey_west(formula, data, lag=...)` |
| `synth` | `Synth.from_variables(data, unit=…, time=…, depvar=…, predictors=[…], trunit=…, trperiod=…)` |
| `synth2` | `Synth2.from_variables(…)`，选项同上 |
| `rcm` | `RegressionControlMethod.from_variables(outcome, data, predictors=[…], unit=…, time=…, treated_unit=…, treatment_period=…)` |
| `rd_robust` | `RDRobust.from_variables(outcome, running, data, *, bandwidth=…)` |
| `teffects ra` | `TreatmentEffectsRa.from_variables(outcome, treatment, data, covariates=[…])` |
| `teffects psmatch` | `TreatmentEffectsPsmatch.from_variables(…)` |
| `teffects nnmatch` | `TreatmentEffectsNnmatch.from_variables(…)` |

```python
values = df.dropna(subset=["price", "mpg"])[["price", "mpg"]].to_numpy(dtype=float)
ws.var_granger(ws.VAR(values, lags=1, names=["price", "mpg"]).fit())
ws.vec_rank(values, lags=1)
```

**绘制脉冲响应：`irf_graph()`**

Stata 的 `irf graph oirf` 是「子命令 + 统计量」两段式。`ws.irf_graph(fit, statistic=...)` 画的是同一张图：
每个 (冲击, 响应) 组合一个子图，并带置信带。

```python
fit = ws.VAR(df[["price", "mpg"]], lags=2).fit()
ws.irf_graph(fit, statistic="oirf")                      # 四个组合
ws.irf_graph(fit, statistic="oirf", periods=12)          # 更长步长
ws.irf_graph(fit, statistic="oirf", impulse="mpg", response="price")   # 单个面板
ws.irf_graph(fit, statistic="fevd")                      # 方差分解
```

`var` 之后**定义了五个**统计量：`irf`、`oirf`、`cirf`、`coirf`、`fevd`。Stata 的语法也接受
`dm`、`cdm`、`sirf`、`csirf`、`sfevd`，但在 `var` 之后这些单元格 Stata 一律打印 `.`
（它们属于 ARDL/ECM 族与 `svar`）。本包会拒绝并说明它们属于哪种模型，而不是画成 0。

| | |
|---|---|
| `impulse=`、`response=` | 对应 Stata 的 `impulse()` / `response()`，用于收窄面板 |
| `show_ci=False` | 对应 Stata 的 `noci` |
| `level=0.99` | 对应 Stata 的 `level(99)` |
| `individual=True` | 每个组合单独一张图，而非一张图多个子图 |
| `same_y=True` | 各面板共用纵轴——默认关闭，与 Stata 一致 |
| `periods=` | 最后一个步长（含） |
| `lstep=`、`ustep=` | 对应 Stata 的 `lstep()` / `ustep()`，裁剪报告的步长区间 |

`ws.irf_series(fit, statistic=...)` 返回同样的数值而不绘图，对全部统计量都形如
`(step, response, impulse)`，因此只需要记住一种索引约定。

两个实测陷阱值得知道，因为弄错时看起来都很合理。`coirf` 是**正交化**响应的累积和；
statsmodels 自带的 `orth_cum_effects` 是另一条序列（第 4 步 `.008323` 对 Stata 的 `.008195`）。
`fevd` 来自一个以 step 1 开头的 `(response, step, impulse)` 数组，因此要补上 Stata 的全零第 0 步；
轴序弄反会把 `.121271` 与 `.002094` 对调。


**比较形状：`irf_ograph()`**

`irf graph` 给每个组合一个子图；`irf ograph` 把多条叠到**同一**坐标轴上，形状可直接比较：

```python
ws.irf_ograph(fit, impulse="mpg", response="price", statistic=["oirf", "coirf"])
ws.irf_ograph(fit, ographs=[("price", "price", "oirf"), ("mpg", "mpg", "oirf")])
```

后一种就是 Stata 自己的 `(impulse response statistic)` spec 列表。只有叠加**单个** spec 时才画
置信带——同一轴上多个重叠区间无法阅读。

**第三个变体 `irf_cgraph()`。** 三者只在面板的排布方式上不同，这正是它们容易被混淆的原因：

| 命令 | 一个「spec」变成 | 图形 |
|---|---|---|
| `irf_graph()` | 一个面板 | 所有组合并排 |
| `irf_ograph()` | 一条线 | 多条序列叠在同一坐标轴 |
| `irf_cgraph()` | 一个面板 | 多个 spec 组合成多个子图 |

```python
ws.irf_cgraph(fit, specs=[("price", "mpg", "oirf"), ("price", "mpg", "fevd")])
ws.irf_cgraph(fit, specs=[("price", "price", ["oirf", "cirf"])])   # 一个面板，两条序列
```

一个 spec 可以带多条统计量，它们共享该面板并附图例。

**保存图形。** 每个绘图调用都接受 `save=`（对应 Stata 的 `isaving()`）。配合 `individual=True`
时各面板会输出**带编号**的文件（`panel1.png`、`panel2.png`……），这正是 `iname(stub)` 的语义——
全部写到一个路径只会剩下最后一张。

### `prais` 与它的 `corc` 选项

`corc=True` 是**另一张表**，不只是另一个估计量：它丢弃变换后的第一个观测，
因此拟合 `N-1` 行，总自由度为 `N-2`。

| 项目 | `prais` | `prais, corc` |
|---|---|---|
| 标题 | `Prais–Winsten AR(1) regression` | `Cochrane–Orcutt AR(1) regression` |
| `Number of obs` | N | **N-1** |
| `Total` 自由度 | N-1 | **N-2** |
| `Adj R-squared` | 0.5799 | **0.6068** |

两种变体都按**公式书写顺序**列出系数，`_cons` 排在最后，与 Stata 的 `e(b)` 一致
——`consumption ~ temp + price + income` 打印为 `temp, price, income, _cons`。

```python
# `corc` 表捕获自 icecream.dta；这里改用随包附带的 auto.csv 列，示例在任何环境都能跑。
ws.Prais.from_formula("price ~ mpg + weight", df).fit()             # Prais-Winsten
ws.Prais.from_formula("price ~ mpg + weight", df, corc=True).fit()  # Cochrane-Orcutt
```

`prais` 与 `newey_west` 是估计命令，提供与其它估计器一致的类形式（R2.7）。
薄函数包装自 0.3.42 起弃用（R-N5）：仍可用、数字相同，但会发出 `DeprecationWarning`。
新代码请使用类入口：

```python
ws.Newey.from_formula("price ~ mpg + weight", df, lag=2).fit()
```

> **参数顺序，以及 `fit()` 为什么没有 `cov_type`。** `Prais(data, formula)` 沿用函数的
> 位置顺序，与本包其它 `from_formula` **相反**——已有 52 处按位置传
> `ws.prais(frame, FORMULA)`，若交换两者不会报错，而会把 DataFrame 当成公式去解析。
> 要标准顺序请用 `Prais.from_formula(formula, data)`。两者的 `fit()` 都**不接受
> `cov_type`**：Stata 的 `prais` 与 `newey_west` 没有 `vce()` 选项，方差是估计量的一部分，
> 提供一个 `cov_type` 参数等于承诺一个无法兑现的选择。

### 后估计

| Stata | westata |
|---|---|
| `test` | `res.test(...)` |
| `lincom` | `res.lincom(...)` |
| `margins` | `res.margins(...)` |
| `linktest` | `ws.linktest(res)` |
| `suest` | `ws.suest([fit_a, fit_b])` |
| `var_granger` | `ws.var_granger(var_fit)` |
| `predict` | `res.predict(...)` |
| `esttab` / `outreg2` | `ws.etable([...])` |
| `summarize` | `ws.summarize(frame, ["y", "x1"])` |
| `ereturn list` | `format_ereturn_list(res)` |
| `panel_serial` | `ws.panel_serial(data, "y ~ x1 + x2", entity=..., time=...)` |

### `panel_serial`：面板序列相关（Wooldridge 检验）

`panel_serial` **不是 Stata 自带命令，也不在 SSC 上**，它由 Drukker 维护：

```stata
net install panel_serial, from("http://www.stata.com/users/ddrukker")
```

它的主体只有四行，做的是：对**因变量与每一个回归元**做一阶差分（无常数项、按面板聚类），
把残差再对其自身滞后做同样的回归，然后检验滞后系数是否等于 **−0.5**。
用 −0.5 而不是 0，是因为对 AR(1) 误差差分后系数是 `rho − 1`，没有序列相关时正好是 −0.5；
若对着 0 检验，任何数据都会「显著」。

```python
# 上面的数字来自 lin_1992.dta（province × t）；指南的 df 是 auto.csv，
# 这里用它造一个合成面板，行为完全一样。
panel_like = df.assign(
    province=(np.arange(len(df)) % 12) + 1,
    t=(np.arange(len(df)) // 12) + 1,
)
result = ws.panel_serial(panel_like, "price ~ mpg + weight", entity="province", time="t")
print(result)
```

**差分走在 (面板, 期) 轴上，不是行轴上。** 若某个省缺了某一期，缺口两侧的差分**都是缺失**。
`lin_1992.dta` 每个省都缺 `t == 11`，因此样本是 476 − 56 = **420**；按行序配对会留下 474 行，
`r(corr)` 从 −0.19258 变成 −0.20871。实测对拍：`corr` 差 2.7e-10、`F` 差 8.4e-09、
`p` 差 4.5e-12，输出块逐字符一致。

Stata 的 `, output` 会在检验块之前打印那个一阶差分回归。这个回归**是返回的，不会丢弃**——
检验本来就要用它的残差，而差分方程本身也是值得看的估计结果：

```python
print(result.first_stage.summary())   # D.y ~ D.x... 的拟合：聚类、无常数项
result.first_stage.params             # 系数，按 `d_<变量名>` 索引
result.first_stage_table()            # 同一张表的字符串形式
```

`.first_stage` 是普通的 `StataResults`，`params`/`bse`/`e`/`summary()` 都能用。
只想拿三行检验结果时传 `keep_first_stage=False`。`lin_1992.dta` 实测：
`.first_stage` 给出 N = 420、`R-squared = 0.5797`、`Root MSE = .11179`、
`F(9, 27) = 902.61`，且每个系数与聚类标准误与 Stata 的差都在 5e-7 以内。

```python
res = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit()
res.test("weight")                       # 单个约束
res.test("weight", "C(foreign)[T.1]")    # 联合检验
res.lincom("weight + 1000*C(foreign)[T.1]")
```

> **命名细节。** 因子水平的系数名沿用公式里的写法，必须原样引用：`C(foreign)[T.1]`，不是
> `foreign`。`test` 与 `lincom` 按名精确匹配，`*` 可作通配符。

## 与 Stata 的同数据对照

下面每条命令都在同一份数据数组上跑过两个程序。数据在 `docs/data/`，数值在
`docs/comparison.json`，本节由该文件生成。

**共 21 条命令。10 条达到机器精度（相对偏差低于 1e-12），16 条优于
1e-9。** 表格按最差情况排序，需要先看的在最上面。

| Stata 命令 | N | `b` 最大相对偏差 | `se` 最大相对偏差 | 判定 |
|---|---|---|---|---|
| `xtreg y x1 x2, be` | 1600 | 3.6e-16 | 3.1e-16 | 机器精度 |
| `xtreg y x1 x2, fe` | 1600 | 4.5e-16 | 3.2e-16 | 机器精度 |
| `xtreg y x1 x2, re` | 1600 | 1.2e-15 | 9.6e-16 | 机器精度 |
| `ivregress 2sls y_iv w (x_endog = z1 z2)` | 600 | 6.9e-15 | 6.1e-15 | 机器精度 |
| `regress price weight mpg, vce(robust)` | 74 | 2.0e-14 | 9.4e-15 | 机器精度 |
| `regress price weight mpg foreign` | 74 | 3.1e-14 | 7.7e-15 | 机器精度 |
| `tobit rep78 weight length, ll(0)` | 74 | 1.1e-15 | 2.6e-13 | 机器精度 |
| `sureg (price weight mpg) (mpg weight foreign)` | 74 | 5.8e-13 | 6.1e-15 | 机器精度 |
| `sureg (price weight mpg) (mpg weight foreign), vce(robust)` | 74 | 5.8e-13 | 2.0e-14 | 机器精度 |
| `regress price weight i.foreign` | 74 | 6.8e-13 | 4.2e-16 | 机器精度 |
| `poisson gear_ratio weight` | 74 | 1.18e-12 | 1.5e-13 | 浮点噪声 |
| `probit hi weight length` | 74 | 1.06e-11 | 2.38e-12 | 浮点噪声 |
| `rreg price weight length, nolog` | 74 | 3.5e-13 | 2.70e-11 | 浮点噪声 |
| `etregress y_treat w, treat(treated = z1 z2) twostep` | 600 | 6.0e-14 | 2.71e-11 | 浮点噪声 |
| `nbreg count w, dispersion(constant)` | 600 | 1.17e-12 | 4.62e-11 | 浮点噪声 |
| `qreg price weight length, q(.5)` | 74 | 6.8e-14 | 8.15e-11 | 浮点噪声 |
| `nbreg count w` | 600 | 4.13e-09 | 8.37e-10 | 极好 |
| `logit hi weight length` | 74 | 1.87e-08 | 1.30e-08 | 极好 |
| `heckman y_sel w, select(observed = z1 z2) twostep` | 600 | 1.1e-14 | 6.96e-08 | 极好 |
| `xtlogit binary x1 x2, fe` | 1600 | 6.20e-08 | 3.21e-05 | 很接近 |
| `xtpoisson count x1 x2, fe` | 1600 | 3.70e-08 | 5.80e-05 | 很接近 |

### `estat ovtest` 与它的 `rhs` 选项

默认检验**拟合值**的幂次；`rhs=True` 检验**自变量**的幂次。
两个细节决定数值，且都无法从输出看出来：

* **只有连续自变量参与**，每个贡献三个幂次（重标定到 `[0, 1]` 后取 `x^2, x^3, x^4`）。
  指示变量列被完全跳过。若模型里**没有任何连续自变量**才会被拒绝——这正是 Stata
  「powers of all explanatory variables collinear」的含义。
* **幂次排在你自己变量的前面进入辅助模型**，所以与幂次重复的那个**用户变量**才被剔除。
  `grilic.dta` 上令 `expr2 = expr**2`：

  | | F | p |
  |---|---|---|
  | Stata | `F(11, 741) = 1.73` | `0.0626` |
  | 不按该顺序 | `F(10, 741) = 1.27` | `0.2421` |

  报告的 `df` 数的是**存活的幂次**个数，不是辅助回归的参数个数。
* **不带常数项的拟合会被拒绝**，两条路径都拒。`ovtest.ado:7` 第一行就是
  `_isfit cons anovaok`，所以 `reg y x1 x2, noconstant` 后跑 `estat ovtest`，Stata 答
  `not appropriate after regress, nocons`（r(301)）。这是**先决条件**而非选项检查，漏掉它
  不只是不整洁：未加守卫的默认路径曾对一个 Stata 根本不肯检验的拟合返回
  `F(3, 195) = 64.86, p = 3.9e-29`。（`estat imtest` 反而**接受** `noconstant` 拟合，
  所以这条规则只属于那些以常数项为前提的检验。）
* **若某个自变量恰是另一个的精确多项式，`df` 会变得依赖列序**，而这是本包唯一无法与 Stata
  对齐的情形。`exper` 旁边放 `exper2 = exper**2` 时，辅助设计阵里有两列方向相同，丢哪一列
  会改变 `df`。此时 `OvTestResult.ambiguous` 为 `True`，打印块里带一行 warning；普通模型不会
  触发。Stata 实测：关掉内部列重排（`set tol r 0`）后其输出与本包完全一致；但开启时丢哪一列
  既取决于数值，也取决于变量的**存储精度**——仅 `recast double` 就让 Stata 在完全相同的数字上
  从 `df = 8, F = 3525.13` 变成 `df = 7, F = 1.06`。十一轮实测排除了逐列精确相关、各种容差的
  累加 sweep、pivoted QR、贪心最小对角元、回溯消除以及七种列排序；它们都给出合法的极大无关组，
  只是不是 Stata 那一个。`_regress` 是编译内建命令，无可读源码，其选列规则只能由 StataCorp 提供。

```python
# lnw/expr2 属于 grilic.dta；本指南的 df 是 auto.csv，故示例改用其中的连续变量。
# 两种数据下行为相同。
fit = ws.Regress.from_formula("price ~ mpg + weight", df).fit()
print(ws.estat_ovtest(fit))            # 拟合值的幂次
print(ws.estat_ovtest(fit, rhs=True))  # 自变量的幂次
```

### `estat bgodfrey` 与它的 `nomiss0` 选项

Breusch-Godfrey 与 `estat dwatson` 有一点差别，读输出前值得先知道：
滞后残差的前 `p` 个缺失值**默认被替换为 0**，辅助回归因此保留全样本。
`nomiss0` 则保持它们缺失，辅助回归随之少掉 `p` 行。

统计量是 `e(N) * e(r2)`，其中 `e(N)` 是**辅助**回归的观测数，
所以这个选项改变的是统计量本身，而不只是自由度：

| 阶数 | 默认 | `nomiss0` |
|---|---|---|
| 1 | 4.237 | 4.704 |
| 2 | 4.487 | 5.111 |
| 3 | 4.775 | 5.053 |
| 4 | 5.099 | 5.679 |

```python
# 上表捕获自 icecream.dta 的 `regress consumption temp price income`；
# 这里改用随包附带的 auto.csv，示例在任何环境都能直接运行。
fit = ws.Regress.from_formula("price ~ mpg + weight", df).fit()

print(ws.estat_bgodfrey(fit, lags=(1, 2)))                 # 补零，全样本
print(ws.estat_bgodfrey(fit, lags=(1, 2), nomiss0=True))   # 保持缺失
```

### `hausman` 与它的 `sigmamore` / `sigmaless` 选项

`ws.hausman(consistent, efficient, ...)` 复现 Stata 的 `hausman`。当两个估计量的 VCE 不可直接比较时，
需要这两个 sigma 选项：

```python
iv = ws.IV2SLS.from_formula("price ~ weight + [mpg ~ length]", df).fit()
ols = ws.Regress.from_formula("price ~ weight + mpg", df).fit()

print(ws.hausman(iv, ols).statistic)                    # Stata: hausman iv ols
print(ws.hausman(iv, ols, constant=True).statistic)     # hausman iv ols, constant
print(ws.hausman(iv, ols, sigmamore=True).statistic)    # hausman iv ols, sigmamore
```

它们会在**做差之前**缩放其中一个 VCE——`sigmamore` 缩放一致估计量一侧，`sigmaless` 缩放有效估计量一侧
——缩放因子是 `s2` 之比的平方，而 `s2` 取 `e(sigma)`，缺失时回退到 **`e(rmse)` 本身**
（不是它的平方）。

**报告的 `df` 是差分矩阵的秩，不是系数个数。** 秩小于系数个数时，输出顶部还会多出 Stata 那条
五行 `Note:`；差分矩阵非正定时，最后一行是 `(V_b-V_B is not positive definite)`。
在 grilic 上用 `reg` 加 `ivregress 2sls`、再执行 `hausman iv ols` 的实测：

| 选项 | chi2 | df |
|---|---|---|
| 默认 | 3.422654895 | 6 |
| `constant` | 3.422654895 | 7 |
| `sigmamore` | 3.843794583 | 1 |
| `sigmamore constant` | 3.843794583 | 1 |
| `sigmaless` | 3.437051055 | 1 |

Stata 的列标题取 `estimates store` 时起的名字。设置每个结果的 `estimation_label` 即可对齐：

```python
# set on the two results before calling hausman:
iv.estimation_label, ols.estimation_label = "iv", "ols"
```

### `tsset` 的对应物：`time=` 参数

Stata 里 `estat bgodfrey` / `estat dwatson` / `wntestq` / `corrgram` 都先调
`_ts ... , sort onepanel` 取时间变量，再用 `tsrevar l(...)` 或 `L.` 造滞后。
**`L.` 是定义在时间轴上的**，所以某个期在样本里缺失时，该行的滞后是**缺失值**，
而不是上一行——把缺口两侧直接接起来会得到一个看着合理、实际不同的数。

本 API 没有 `tsset` 这一步，行序即时间序。若样本有缺口，用 `time=` 把时间轴交给它：

```python
# 加一列期号，并故意抹掉其中一期：不给 `time=` 时滞后会把缺口两侧的行接起来，
# 而这正是 `L.` 不会做的事。
time_series = df.assign(year=range(1, len(df) + 1)).drop(index=10).reset_index(drop=True)
gapped = ws.Regress.from_formula("price ~ mpg + weight", time_series).fit()

ws.estat_bgodfrey(gapped, lags=1)               # 按行序取滞后
ws.estat_bgodfrey(gapped, lags=1, time="year")  # 按 year 取滞后，缺口处滞后缺失
```

`time=` 接受**列名**或**与估计样本等长的期数值数组**；`delta=` 对应 `tsset` 的
`Delta:`（默认 1，必须是正整数，分数期值 `tsset` 自身就拒绝）。

实测口径（`icecream.dta`，删掉 `time == 5`，重估 n = 29）：

| 命令 | 按行序 | `time=`（= Stata） |
|---|---|---|
| `estat bgodfrey, lags(1)` | 3.286 | **4.220** |
| `estat dwatson` | 1.0868969 | **.8930395** |
| `wntestq e1, lags(4)` | 4.3302 | **3.9550** |

有缺口时 Stata 会先打一行说明，本包逐字符复现：

* `estat bgodfrey` / `estat dwatson`：`Number of gaps in sample = 1`（其后空一行再打表）
* `wntestq` / `corrgram`：`(note: time series has 1 gap)`（复数时 `gaps`）

**默认滞后阶数是 `max(1, min(int(n/2) - 2, 40))`**（`ac.ado:71`、`corrgram.ado:18`），
与上一次回归估了几个参数无关，且有 **40 的上限**。
在 n = 758 上 Stata 报 `chi2(40)`，而不是按 `(n-k)//2` 会得到的 377。

面板数据一律拒绝：`_ts ..., onepanel` 的后果是 `sample may not include multiple panels`
（r(459)）；`areg` / `reghdfe` / `newey_west` / `xtreg` 拟合则报 `estat bgodfrey not valid`（r(321)）。

### Stata 在表格前后打印的说明文字

Stata 的输出不只是数字：它还会打印 note、警告和迭代日志，解释**数据发生了什么**。
本包复现其中确定性的部分，并刻意不伪造属于 Stata 自身优化器的内容。

| 位置 | 文字 | 是否复现 |
|---|---|---|
| `estat ovtest, rhs` | `note: <name> omitted because of collinearity.` | 是，按 Stata 的顺序 |
| `prais` / `prais, corc` | `Iteration k:  rho = 0.0000` …（完整日志） | 是，逐字符一致 |
| `xtlogit, fe` | `note: multiple positive outcomes within groups encountered.` 及折行的组说明 | 是 |
| `xtpoisson, fe` / `xtnbreg, fe` | `note: N group(s) (N obs) dropped because of all zero outcomes` | 是；文案按命令区分 |
| `poisson` / `nbreg` 用于非整数因变量 | `note: noncount dependent variable encountered; ...` / `note: you are responsible for interpretation of non-count dep. variable` | 是 |
| `logit` / `probit` | `Iteration 0:  Log likelihood = -45.03321` | 是，零模型值，精确一致 |
| 优化未收敛的 ML 估计 | `Warning: Convergence not achieved.`（末行） | 是 |

**两处刻意省略**。ML 的**中间**对数似然来自 Stata 的 `moptimize` 路径，
换一个优化器就无法复现；打印本包自己的轨迹会「形似 Stata 却每行都对不上」。
因此只显示 `Iteration 0` 与表头中本来精确的 `Log likelihood = ...` 行。
`prais` / `xtpcse` 关于时间缺口的 note 需要 `tsset` 时间变量，
而这两个估计量的签名不接收它（上文那些序列相关命令可以，通过 `time=`），故不猜测。

完整审计（9 轮、57+ 次活体捕获、扫描 3962 个 `.ado` 文件）见 `NOTES_AUDIT.md`。

### Stata 在表格前后打印的说明文字

Stata 的输出不只是数字：它还会打印 note、警告和迭代日志，解释**数据发生了什么**。
本包复现其中确定性的部分，并刻意不伪造属于 Stata 自身优化器的内容。

| 位置 | 文字 | 是否复现 |
|---|---|---|
| `estat ovtest, rhs` | `note: <name> omitted because of collinearity.` | 是，按 Stata 的顺序 |
| `prais` / `prais, corc` | `Iteration k:  rho = 0.0000` …（完整日志） | 是，逐字符一致 |
| `xtlogit, fe` | `note: multiple positive outcomes within groups encountered.` 及折行的组说明 | 是 |
| `xtpoisson, fe` / `xtnbreg, fe` | `note: N group(s) (N obs) dropped because of all zero outcomes` | 是；文案按命令区分 |
| `poisson` / `nbreg` 用于非整数因变量 | `note: noncount dependent variable encountered; ...` / `note: you are responsible for interpretation of non-count dep. variable` | 是 |
| `logit` / `probit` | `Iteration 0:  Log likelihood = -45.03321` | 是，零模型值，精确一致 |
| 优化未收敛的 ML 估计 | `Warning: Convergence not achieved.`（末行） | 是 |

**两处刻意省略**。ML 的**中间**对数似然来自 Stata 的 `moptimize` 路径，
换一个优化器就无法复现；打印本包自己的轨迹会「形似 Stata 却每行都对不上」。
因此只显示 `Iteration 0` 与表头中本来精确的 `Log likelihood = ...` 行。
`prais` / `xtpcse` 关于时间缺口的 note 需要 `tsset` 时间变量，而本 API 不接收该变量，
故不猜测。

完整审计（9 轮、57+ 次活体捕获、扫描 3962 个 `.ado` 文件）见 `NOTES_AUDIT.md`。

### `estimates table` —— 多个模型并排

`ws.render_estimates_table` 复现 Stata 的 `estimates table m1 m2 ..., b se`。它与 `esttab` 是**不同的
布局**（没有列号、没有依赖变量行、末尾有 `Legend:` 行），并且支持任意多个模型。

```python
fit_a = ws.Regress.from_formula("price ~ mpg", df).fit(cov_type="HC1")
fit_b = ws.Regress.from_formula("price ~ mpg + weight", df).fit(cov_type="HC1")
print(ws.render_estimates_table([fit_a, fit_b], model_names=["a", "b"], se=True))
```

几何是固定且可推导的：14 字符的标签槽，之后每个模型 13 列；名称居中、超过十个字符缩写；
数值在 `|v|≥1` 时用八位有效数字，否则用八位小数。

**稳健 VCE 因命令而异。** `regress ..., r` 是 HC1，而 `ivregress ..., r` 是 HC0；因此混合
Regress 与 IV 模型的表格需要在 Regress 上用 `cov_type="HC1"`、在 IV 上用 `"HC0"`。若统一用 HC0，
每个 Regress 标准误都会被 `sqrt(n/(n-k))` 缩放。

### `estimates table`、`esttab` 与它们的选项

`ws.render_estimates_table` 用同一个入口服务 Stata 的两种表格。它们是**不同的表**，不是一个开关：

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

| | `estimates table` | `star(...)` | `mtitle=True`（esttab）|
|---|---|---|---|
| 规则线 | `14 + 13n` | `14 + 16n` | `12 + 16n` |
| 标签槽 | `    Variable \| ` | 同左 | 无 |
| 标准误行 | 有 | 无 | 有 |
| 数值格式 | 8 位有效 / 8 位小数 | 同左 | 3 位有效（≥1 时 4 位）|
| 表尾 | `Legend: b/se` | `Legend: * p<.1; ...` | `N` / `R-sq` 行 + 两行注记 |

**`star()` 会改变列宽**，且星号挂在右对齐数字**之后**，因此带星的系数比其下的标准误更靠右。

`stats` 接受 `N`、`r2`、`r2_a`、`rmse`。

**esttab 的屏幕表格选项**

`mtitle=True` 会切到 `esttab` 布局，其余 esttab 单元格选项可进一步控制行。要用完整选项集，直接
构造 `EsttabOptions` 并调用渲染器：

```python
from westata.results.esttab_options import EsttabOptions
from westata.results.esttab_render import render_esttab_table

options = EsttabOptions(
    second_row="p",          # se / t / p / ci 之一；单独 b 仍会打印 t
    stars=True,
    star_levels=(0.05, 0.01, 0.001),   # esttab 默认；不是 estimates table 的 0.1/0.05/0.01
    keep=("s", "expr"),
    order=("expr", "s"),
    rename={"s": "Schooling"},
    stats=("r2",),           # N 总会打印；这里是「追加」
)
print(render_esttab_table(fits, names=names, options=options))
```

五个容易踩的实测行为：

* **单独 `b` 仍会打印 t 值**——省掉 `se` 只是换掉第二行，不是删掉它。
* `b t p` **只打印 `p`**：esttab 只保留一行第二行，"最后一个胜出"。`b se p` 会报错。
* `star(...)` 必须符号与阈值配对——`star(* 0.1 ** 0.05 *** 0.01)` 可用，
  裸写 `star(0.1 0.05 0.01)` 会以 `r(198)` 退出。
* **列宽是推导的**：带星号 16，不带 13，`ci` 为 26。
* `varlabels` 会**抑制块间空行**（21 行变 18 行）。

`notype`、`nomargin`、`margin` 不属于本实现的屏幕表格选项，原因见 `ESTTAB_SPEC.md`。

### 表格布局逐字符一致

上一节比较的是系数**数值**。另一项性质是**打印出的表格本身**：列位置、对齐、
有效数字位数与分隔符。这些通过采集实时 Stata 输出并**逐字符比对**验证，
且在**多个样本量**上做，而不是一个。

下表中每一张表，在所列的每个样本量上都与实时捕获完全一致：

| 表格 | 已验证样本量 |
|---|---|
| `var_select_order` | 100、200、300、900、1500 |
| `var_stable` | 60、200、900、1500 |
| `vec_stable` | 100、300、900 |
| `dfuller` | 4 个样本 × 2 种滞后 |
| `var_lmar`、`var_wle`、`vec_lmar`、`var_granger` | 100、300、900 |
| `estat ic`（Regress、吸收拟合、VAR、zip、zinb）| 各 2–3 个 |
| `estat summarize` | 200、1500、3000，及 1e-5–1e3 多种尺度 |
| `estat overid`、`estat ovtest`、`estat dwatson` | 各 2–3 个 |
| `logit`、`probit`、`poisson`、`nbreg` 表头 | 800、1500 |
| `zip`、`zinb` 表头与方程块 | 300、1000 |
| `irf_table`、`fevd_table`、`esttab`、`summarize` | 各 7–39 行 |

> **只测一个样本量是不够的。** 本次发布修正的缺陷中有九个，
> 在各自最初构建表格所用的那个样本上**完全不可见**：
> 右对齐字段里的短值、小于 1 因而丢掉前导零的统计量、
> 增长到四位数而需要千位分隔符的计数、以及变宽后带动上一行的自由度计数。
> **每一个都需要不同的 n 或不同的尺度才会浮现。**

### 已知的剩余差异

有六处差异是**数值层面**而非表现层面的，予以记录而不是掩盖：

* `estat vif` 的 1/VIF 第 9 位有效数字；
* `var_stable` 在 n ≥ 300 时特征值第 9 位，模数列随之；
* VECM 系数打印的最后一位；
* `zip`/`zinb` 系数第 7 位有效数字。

**没有任何格式字符串能弥补从估计值本身就开始的差异。**

### 逐参数明细

#### `xtreg y x1 x2, be`

数据集 `panel`，Stata 侧 1600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.46407763 | 1.46407763 | 0.09044027402 | 0.09044027402 |
| `x2` | -0.9911839003 | -0.9911839003 | 0.1898587281 | 0.1898587281 |
| `Intercept` | 1.838528861 | 1.838528861 | 0.07239053303 | 0.07239053303 |

#### `xtreg y x1 x2, fe`

数据集 `panel`，Stata 侧 1600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.487257092 | 1.487257092 | 0.03864462641 | 0.03864462641 |
| `x2` | -0.7551388425 | -0.7551388425 | 0.02286842338 | 0.02286842338 |
| `Intercept` | 1.842559819 | 1.842559819 | 0.02176233024 | 0.02176233024 |

#### `xtreg y x1 x2, re`

数据集 `panel`，Stata 侧 1600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 1.484380977 | 1.484380977 | 0.03552691621 | 0.03552691621 |
| `x2` | -0.7584868078 | -0.7584868078 | 0.0227007311 | 0.0227007311 |
| `Intercept` | 1.842531408 | 1.842531408 | 0.07229521854 | 0.07229521854 |

#### `ivregress 2sls y_iv w (x_endog = z1 z2)`

数据集 `sim`，Stata 侧 600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x_endog` | 2.09282723 | 2.09282723 | 0.05198730455 | 0.05198730455 |
| `w` | 0.5002117913 | 0.5002117913 | 0.03644423176 | 0.03644423176 |
| `Intercept` | 1.030126954 | 1.030126954 | 0.0385398934 | 0.0385398934 |

#### `regress price weight mpg, vce(robust)`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 1.746559158 | 1.746559158 | 0.7778369564 | 0.7778369564 |
| `mpg` | -49.51222067 | -49.51222067 | 95.80740087 | 95.80740087 |
| `Intercept` | 1946.068668 | 1946.068668 | 4213.792651 | 4213.792651 |

#### `regress price weight mpg foreign`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 3.46470583 | 3.46470583 | 0.6307489576 | 0.6307489576 |
| `mpg` | 21.85360382 | 21.85360382 | 74.22113859 | 74.22113859 |
| `foreign` | 3673.060378 | 3673.060378 | 683.9782707 | 683.9782707 |
| `Intercept` | -5853.695656 | -5853.695656 | 3376.987425 | 3376.987425 |

#### `tobit rep78 weight length, ll(0)`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0007198789353 | -0.0007198789353 | 0.0004311819354 | 0.0004311819354 |
| `length` | 0.008090822232 | 0.008090822232 | 0.01502867365 | 0.01502867365 |
| `Intercept` | 4.065071154 | 4.065071154 | 1.647842033 | 1.647842033 |

> Stata stores var(e.rep78) = 0.807583; our /sigma = 0.898656 and 0.898656^2 = 0.807583. Slopes match to 1e-15.

#### `sureg (price weight mpg) (mpg weight foreign)`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `price:weight` | 1.335250983 | 1.335250983 | 0.6263626215 | 0.6263626215 |
| `price:mpg` | -117.9644778 | -117.9644778 | 84.00853315 | 84.00853315 |
| `price:_cons` | 4645.845099 | 4645.845099 | 3509.1146 | 3509.1146 |
| `mpg:weight` | -0.006746266877 | -0.006746266877 | 0.0006230708757 | 0.0006230708757 |
| `mpg:foreign` | -2.101224951 | -2.101224951 | 1.049174135 | 1.049174135 |
| `mpg:_cons` | 42.29206513 | 42.29206513 | 2.116824119 | 2.116824119 |

> Stata repeats each name once per equation, so positions are used.

#### `sureg (price weight mpg) (mpg weight foreign), vce(robust)`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `price:weight` | 1.335250983 | 1.335250983 | 0.7599374481 | 0.7599374481 |
| `price:mpg` | -117.9644778 | -117.9644778 | 91.70326703 | 91.70326703 |
| `price:_cons` | 4645.845099 | 4645.845099 | 4053.055856 | 4053.055856 |
| `mpg:weight` | -0.006746266877 | -0.006746266877 | 0.0005313701289 | 0.0005313701289 |
| `mpg:foreign` | -2.101224951 | -2.101224951 | 1.092650401 | 1.092650401 |
| `mpg:_cons` | 42.29206513 | 42.29206513 | 1.746566117 | 1.746566117 |

#### `regress price weight i.foreign`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 3.320736771 | 3.320736771 | 0.3958784154 | 0.3958784154 |
| `C(foreign)[T.1]` | 3637.001296 | 3637.001296 | 668.5829516 | 668.5829516 |
| `Intercept` | -4942.843954 | -4942.843954 | 1345.590935 | 1345.590935 |

> Stata labels the level `1.foreign`; the CSV stores 0/1 so our label is `C(foreign)[T.1]`. The estimates agree.

#### `poisson gear_ratio weight`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.00014941959 | -0.00014941959 | 8.774112833e-05 | 8.774112833e-05 |
| `Intercept` | 1.54811402 | 1.54811402 | 0.2657715184 | 0.2657715184 |

#### `probit hi weight length`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0003137140304 | -0.0003137140304 | 0.0007026668139 | 0.0007026668139 |
| `length` | -0.057869104 | -0.05786910401 | 0.02627042341 | 0.02627042341 |
| `Intercept` | 11.8161567 | 11.8161567 | 3.249590634 | 3.249590634 |

#### `rreg price weight length, nolog`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.6670513483 | -0.6670513483 | 0.5687771336 | 0.5687771336 |
| `length` | 37.72364884 | 37.72364884 | 19.85283308 | 19.85283308 |
| `Intercept` | -93.82767292 | -93.82767292 | 2183.280907 | 2183.280906 |

#### `etregress y_treat w, treat(treated = z1 z2) twostep`

数据集 `sim`，Stata 侧 600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `y:w` | 0.885450556 | 0.885450556 | 0.04264076704 | 0.04264076704 |
| `y:treated` | 1.359499616 | 1.359499616 | 0.1868684707 | 0.1868684707 |
| `y:Intercept` | 1.14523925 | 1.14523925 | 0.1243893358 | 0.1243893358 |
| `treat:z1` | 0.8247960006 | 0.8247960006 | 0.07556662354 | 0.07556662354 |
| `treat:z2` | -0.4380828094 | -0.4380828094 | 0.06418698055 | 0.06418698055 |
| `treat:Intercept` | 0.46625764 | 0.46625764 | 0.06124320345 | 0.06124320345 |

#### `nbreg count w, dispersion(constant)`

数据集 `sim`，Stata 侧 600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `w` | 0.595274193 | 0.595274193 | 0.03809570461 | 0.03809570461 |
| `Intercept` | 0.4996785731 | 0.4996785731 | 0.04863632927 | 0.04863632927 |

> NB1: Var = mu(1 + delta*mu). Both sides store lndelta.

#### `qreg price weight length, q(.5)`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | 1.231139381 | 1.231139381 | 1.535295882 | 1.535295881 |
| `length` | -8.129977876 | -8.129977876 | 53.58860451 | 53.5886045 |
| `Intercept` | 2982.599558 | 2982.599558 | 5893.313894 | 5893.313893 |

#### `nbreg count w`

数据集 `sim`，Stata 侧 600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `w` | 0.6634965543 | 0.6634965531 | 0.04272214976 | 0.04272214972 |
| `Intercept` | 0.4538139093 | 0.4538139112 | 0.04578444104 | 0.04578444101 |

> e(b) is on the lnalpha scale in both; alpha = exp(lnalpha).

#### `logit hi weight length`

数据集 `auto`，Stata 侧 74 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `weight` | -0.0007593003302 | -0.0007593003307 | 0.001423994447 | 0.00142399446 |
| `length` | -0.1005478428 | -0.1005478447 | 0.05186548617 | 0.05186548673 |
| `Intercept` | 21.10931077 | 21.10931113 | 6.46264589 | 6.462645974 |

#### `heckman y_sel w, select(observed = z1 z2) twostep`

数据集 `sim`，Stata 侧 600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `y:w` | 1.159484099 | 1.159484099 | 0.05671698849 | 0.05671698849 |
| `y:Intercept` | 1.061586534 | 1.061586534 | 0.1089878615 | 0.1089878619 |
| `select:z1` | 0.8260395337 | 0.8260395337 | 0.07739636536 | 0.07739637075 |
| `select:z2` | -0.5280892434 | -0.5280892434 | 0.06525157616 | 0.06525157929 |
| `select:Intercept` | 0.3940601347 | 0.3940601347 | 0.06082757555 | 0.06082757746 |
| `lambda` | 0.631022215 | 0.631022215 | 0.1786437028 | 0.1786437035 |

> Stata reports a Mills-ratio coefficient and two `_cons`; positions are used.

#### `xtlogit binary x1 x2, fe`

数据集 `panel`，Stata 侧 1600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 0.9643481998 | 0.9643482478 | 0.1122940975 | 0.1122904893 |
| `x2` | -0.6155301523 | -0.6155301905 | 0.06679084262 | 0.0667899936 |

> Conditional logit: the intercept is conditioned out, so only slopes compare.

#### `xtpoisson count x1 x2, fe`

数据集 `panel`，Stata 侧 1600 个观测。

| 参数 | Stata `b` | westata `b` | Stata `se` | westata `se` |
|---|---|---|---|---|
| `x1` | 0.4878093781 | 0.48780936 | 0.03574819113 | 0.03574611928 |
| `x2` | -0.2964989705 | -0.2964989666 | 0.02157539189 | 0.02157489697 |

> Conditional Poisson: only slopes compare.


## 0.4.1 新增了什么

八项功能，其中两项**改变数字**而不只是扩展接口。

### ARCH-in-mean 与负 GARCH 权重

`arch` 包没有 ARCH-in-mean，且强制 `beta >= 0`。两者出于同一原因重要：当数据要求 V 形方差或负的 GARCH 权重时，
走那个包会把估计压在边界上。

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

fitted_beta = ws.GARCH(y, p=1, q=1).fit()
print(round(float(fitted_beta.params["beta[1]"]), 7))
```

当 `beta` 落在边界上时，模型改用自建似然重新拟合，达到 `beta -.0775982` 对 Stata 的 `-.07730527`。
在普通数据上这条路径不会触发——有测试断言 `beta` 为内点时回退不启动。

`GARCH(archm=True)` 用同一个引擎：ARCHM 回归元是**滞后**条件方差，故均值方程与方差方程互相递归，
没有库模型能表达它。

### ARIMA 的默认 trend 变了

Stata 的裸 `arima` 无论差分阶数都含常数，且 `d = 1` 时那是漂移项。本包过去在 `d > 0` 时丢掉它，
理由是 statsmodels 对积分模型拒绝 `trend="c"`——那是关于后端的事实，却与 Stata 不符。

```python
trended_fit = ws.ARIMA(np.cumsum(np.random.default_rng(7).normal(size=200)), order=(1, 1, 0)).fit()
print("const" in list(trended_fit.param_names))
```

`arima(1,0,0)`、`arima(1,1,0)`、`arima(0,0,1)` 与 `arima(1,0,1)` 现在都与 Stata 吻合到 `1.2e-7`。

### `nl` 的缺失响应

响应含 `NaN` 时 `nl` 过去会抛「Residuals are not finite in the initial point」。现在按 Stata 的做法剔除该行。
只按**表达式引用**的列判断——按整帧剔除也会删掉缺失在**权重**列的行，而那在估计样本外是合法的，
这个错误在被发现前破坏了 23 项权重测试。

### 较小的新增

`regress(mse1=True)` 把误差均方断言为 1，故 `e(rmse)` 精确为 `1.0`，而 `e(mss)`/`e(rss)`/`e(r2)` 与系数不变。
`nl(hasconstant=)` 在自动推断未识别常数项时手工声明。`teffects psmatch(nn_variance=)` 暴露方差阶段的匹配数——
即 `vce(robust, nn(#))` 里的 `nn()`，与点估计的 `nn()` 分开——默认为 Stata 的 2。

`teffects psmatch(psm_adjustment=)` 选择 Abadie-Imbens (2016) 第一阶段修正。它**默认开启**，
因为 `teffects psmatch` 打印的正是这一支；`psm_adjustment=False` 给出 Stata 未公开的
`nocorrection` 分支。在 `nsw_dw` + `cps_controls`（n = 16,177）上实测：带修正 `751.8994`，
不带 `765.7108`，对应 Stata 的 `751.8995` 与 `765.7108`。把默认值弄错不是外观问题——
每个调用方都会拿到高 1.84% 的标准误，而点估计完全相同。

`estat granger` 是新功能：`didregress` 之后的无预期效应检验，可通过 `ws.estat_granger(fit)` 或 `fit.estat_granger()` 调用。

### 0.4.1 不做什么

`didregress vce(hc2)` 保持拒绝。在四个 Stata 生成的夹具上反解其有限样本因子会得到**负的**吸收变量数，
故我们手上的公式不是 Stata 走的那条路——用它作答会给出一个在某些数据上正确、在另一些上偏 62% 的标准误。

ARIMA 的 `diffuse` 与 `condition` 未提供。默认路径已复现 Stata 的 `plain` 似然（AR 模型差 `2e-7`、
含 MA 项差 `8e-8`）；另两个需要自建 Kalman 滤波。


## 已知偏差

上表里的差异分三类，性质完全不同。

### 有限样本修正的约定差别，不是错误


**`logit hi weight, vce(robust)`**

| | 斜率的标准误 |
|---|---|
| Stata `vce(robust)` | 0.0009007456262 |
| westata `cov_type='HC1'` | 0.0009069792356 |
| westata `cov_type='HC0'` | 0.000894638807 |

`HC1` 与 Stata 差 0.69%，`HC0` 差 0.68%。二者之比为
1.0069204992，而 `sqrt(n/(n-1))` = 1.0069204978：

**Stata 对该命令的稳健 VCE 除以 n−1，statsmodels 风格的 HC1 除以 n−k。** 两种取法都有依据，
是有限样本修正的约定差别，不是错误。在 `regress` 上 Stata 用的是 `n/(n-k)`，我们的 HC1 与之
完全一致——分歧只出现在似然类命令上。


### 两个 API 的尺度差别

`tobit` 报告误差尺度时用的量不同：Stata 在 `e(b)` 里存 `var(e.rep78)`，westata 暴露 `/sigma`。
换算关系是精确的：

```
Stata  var(e.rep78) = 0.807583
westata       /sigma = 0.898656
0.898656²            = 0.807583
```

所以斜率一致到 1e-15，尺度差一个平方根的关系。直接把两者相比会显示 11% 的"差异"，而它
完全是单位问题。

### 部分命令的观测数不同

有些行的 `N` 两侧不一样。每个都不是错误，而是下面四种情况之一：

| 命令 | Stata `e(N)` | westata `nobs` |
|---|---|---|
| `xtreg, be` | 1600 | 200 |
| `tobit` | 74 | 69 |
| `sureg` | 74 | 148 |
| `sureg vce(robust)` | 74 | 148 |
| `heckman twostep` | 600 | 354 |
| `xtlogit, fe` | 1600 | 1488 |
| `xtpoisson, fe` | 1600 | 1592 |

1. **`e(N)` 数的是什么。** `sureg` 是方程组：Stata 报**每条方程**的样本量，westata 报堆叠后残差
   向量的长度（方程数 × 行数），因为结果对象是按这个校验 `nobs` 的。两条方程 74 行，就是 74 与 148。
2. **缺失值被剔除。** `tobit` 对 `rep78` 会去掉 5 个缺失观测，估计样本是 69，而 Stata 的 `e(N)`
   仍报 74。我们报实际用到的样本。
3. **条件化与组内平均。** `xtlogit, fe` 与 `xtpoisson, fe` 会条件掉结果从不变化的个体
   （1600 → 1488 与 1592）。`xtreg, be` 塌缩成每个个体一个观测，所以它的 `N` 是**组数**而不是
   行数（1600 → 200）。我们报估计器真正用到的行，Stata 报进入的行。
4. **一个模型两个样本。** `heckman` 全样本 600、被观测样本 354，两个数都对，数的是不同的东西。
   我们报全样本，使 `nobs` 描述模型自身的数据，另一个在 `e.N_selected`。

无论哪种情况，系数与标准误都达到上表的精度，那才是关键。把这些数列出来，是因为单独看
148 与 74 会被当成 bug。

### 等级为 E1 的命令

15 条注册条目在至少一次调用上实测偏离。完整排查记录见 `docs/GAP_REGISTER.md`，
概要：

| 命令 | 实测最差 | 原因 |
|---|---|---|
| `xtgls` | 5.5e-07 | 跨方程 Sigma 秩亏（组数多于期数）时它曾是本表最差项（**3.4e+00**）。**已修复**：Stata 的 `xtgls.ado:357` 用 `syminv()`——**对称主元 SWEEP** 产生的 g2 广义逆，不是 Moore–Penrose 伪逆。按此实现后 `e(b)`/`e(V)` 复现到 5.5e-07；穷举 593,775 个秩 6 主元集合，恰好 1 个匹配，说明规则是被辨识的而非拟合的。 |
| `teffects nnmatch` | 7.1e-02 | 仅标准误；点估计精确（3.6e-15）。依赖编译版 Mata。 |
| `frontier` | 4.3e-02 | 仅 `distribution(exponential)`，测试数据上 `sigma_u` 近乎不可识别。在 Stata 估计值处似然完全一致。 |
| `bsqreg` | 3.0e-02 | Bootstrap VCE。系数精确（3.4e-16）；重抽样估计量在有限重复数下不收敛。 |
| `permute` | 1.2e-02 | Stata 的洗牌顺序无法从输出反推。 |
| `arima` | 5.5e-03 | 优化器停止点不同；我们的似然值**更高**。 |
| `rreg` | 1.0e-03 | 最终 biweight 权重。 |
| `xtlogit, pa` | 1.1e-03 | GEE 工作相关矩阵处理（P9 fixture 实测）。在 `retest/stata_output/panel.md` 的 30×6 参考面板上同一命令只有 **2.4e-07**，所以这个量级依数据而变。 |
| `xttobit` | 2.3e-05 | 仅 `_cons` 行，且是 Stata 自己的停止点：在 Stata 的估计点处似然**更低**（`-160.4907664596`）、得分约 `6e-05`，而我们处 `-160.4907664594`、得分 `<1e-6`。不在该平坦方向上的斜率一致到 1e-07。 |
| `heckman` | 1.9e-05 | 两步法标准误。ML 路径是独立的精确估计。 |

有一项能力**缺失而非近似**：`teffects nnmatch, biasadj()` 抛 `UnsupportedError`。

其中几项是**证明过不可达**，不是没做完：秩亏系统没有唯一答案；部分命令调用没有可读源码的编译
字节码；追上 Stata 的停止点意味着报告一个更差的解；bootstrap 在任何有限重复数下都无法逐点一致。

## 复现这里每一个数字

```bash
# 数据集（auto.dta 是 Stata 自带的，另两个由固定种子生成）
.venv/Scripts/python.exe docs/build_doc_data.py

# 重跑全部对照并重写 comparison.json
.venv/Scripts/python.exe docs/collect_comparison.py

# 由 JSON 重新渲染本指南（中英文各一份）
.venv/Scripts/python.exe docs/generate_guide.py
.venv/Scripts/python.exe docs/gen_guide_zh.py
```

前两条需要 Stata 授权，测试套件不需要：

```bash
.venv/Scripts/python.exe -m pytest -q
```

`tests/test_docs_zh.py` 会执行中文文档里的每个代码块，并核对数字与英文版同源；中文版不是
一份无人验证的副本。

### 已接受的差异：VECM 协整块的 `chi2`

`vec` 的 `Cointegrating equations` 块为每个协整关系打印一个 `chi2`。Stata 的
`_vecauxdisp.ado` 通过下面的命令生成它：

```stata
quietly test [_ce1]:`vlist'
```

因此该统计量是 beta 自由项的**联合 Wald 检验**：

```
chi2 = b_free' V_beta^-1 b_free            (df = K - r)
```

其中 `V_beta` 是 Stata 内部 `e(V_beta)` 的自由块。**非对角项至关重要**：在 `mpyr.dta`
（`vec logmr logy r, lags(2) rank(1)`）上其相关系数为 `-0.3986`，于是

| | `chi2` |
|---|---|
| 联合 Wald `b'V^-1b` | **794.115468** |
| Stata | **794.1155** |
| 本包（对角和） | 927.74 |

在另一份数据上，同一联合形式为 3532.716610，Stata 为 3532.717（本包对角和 3425.16）。
两份数据的 `P>chi2` 都是 `0.0000`，**推断结论不变**。

**为何接受而不修复**。Stata 不通过 `e()` 暴露 `V_beta`——它只是 `_vecauxdisp.ado` 渲染表格
时临时 post 的内部矩阵。四种重建方法均已实测并否定：

* statsmodels 的 `cov_params_default` beta 块相关性不符（mpyr 上 `+0.18` 对 `-0.40`，
  第二份数据上 `+0.24` 对 `+0.17`）；
* 教科书中的 Johansen 形式 `(alpha' Sigma^-1 alpha)^-1` 乘 `Sigma`，两份数据分别差
  775 倍与 9e6 倍；
* 对集中似然做数值 Hessian 求逆，得到 `chi2` 712.34 与 3449.18，相关系数 `-0.451` 与
  `0.244`——**方向都错**，不只是尺度；
* 打印出来的 beta 标准误只有 6 位小数，精度不足以反解非对角项。

因此**公式已知且已验证**（上面的联合 Wald 行与 Stata 相差 4e-8），但输入矩阵在这里拿不到。
用两个观测到的 `chi2` 拟合修正量属于调参而非实现，换一份数据就会失败——所以保留只算对角的
值，并把差异记录下来。`vec` 表中的其余内容，包括协整 `_cons`、beta 与 alpha 系数、方程常数
及其标准误，都与 Stata 精确一致。
