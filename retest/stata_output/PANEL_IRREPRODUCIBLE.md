# `xtgls, panels(correlated)`：曾经不可复现，现已复现（含完整命令、输出与修正过程）

> 本文原收录"当前仍无法复现"的 Stata 命令。**该命令现已复现**（相对差 5.45e-07），
> 所以这里的定位改为：这个案例的完整记录 —— 数据、Stata 逐字输出、以及**一次被推翻的
> 错误结论**的修正过程。八个面板命令现在全部处于 Stata 打印精度内。

## 1. 结论先说

| 项 | 状态 |
|---|---|
| 命令 | `xtgls y x1 x2, panels(correlated)` |
| 数据 | 30 组 × 6 期平衡面板，180 行（`retest/stata_output/panel_data.dta`，另有同名 `.csv`） |
| 为何曾经对不上 | `Sigma` 为 30×30 但**秩仅 6**（期数 < 组数），且本包用了 **Moore–Penrose 伪逆** |
| 真正的解法 | `xtgls.ado:357` 用 `syminv()`——**对称 SWEEP 的 g2 广义逆**，不是伪逆 |
| 现在的一致性 | `e(b)` **4.4e-08**、`e(V)` **5.4e-07**、打印值逐字符一致 |
| 主元集合是否唯一 | 穷举 593,775 个秩 6 组合，**恰好 1 个**匹配（§4.2） |
| 是否仍需你决策 | **不再需要**（原 `options.md` §19 的 A/B/C 已由事实消解） |

## 2. 数据生成命令（可直接复制运行）

数据由 numpy 生成后经 `pystata` 在内存中交给 Stata。**Stata 自身 RNG 无法复现它**
（已实测：换 4 个 seed 均不匹配，`retest/build_panel_in_stata.py`；两者是不同的生成器）。
因此可复现的载体是**数据文件**：

| 文件 | 用途 |
|---|---|
| `retest/stata_output/panel_data.dta` | **推荐**：Stata 原生格式，`use` 即用，存储类型与标签一并携带 |
| `retest/stata_output/panel_data.csv` | 全精度 CSV（`%.17g`），供非 Stata 读者或 `import delimited` |

两条路径都已实测可从零复现 Stata 的捕获输出
（`.dta` 差 7.6e-09、CSV 差 4.5e-09，见 §6）。

## 2.1 直接使用 `.dta`（推荐）

```stata
use "panel_data.dta", clear
describe
xtset id t
count if !missing(y)
```

```text
. describe

Contains data from panel_data.dta
 Observations:           180                  Reference panel: seed 2026, 30
                                                panels x 6 periods
                                                (retest/stata_output/panel.md)
    Variables:             9                  12 Dec 2026 17:25
-------------------------------------------------------------------------------
Variable      Storage   Display    Value
    name         type    format    label      Variable label
-------------------------------------------------------------------------------
id              int     %8.0g                 panel identifier (0-29)
t               int     %8.0g                 period (0-5)
y               double  %10.0g                y = 1 + .8*x1 - .5*x2 + u +
                                                N(0,.25)
x1              double  %10.0g                regressor 1
x2              double  %10.0g                regressor 2
z               double  %10.0g                instrument (unused by these
                                                commands)
yb              int     %8.0g                 1(y + logistic() > 0.9)
yc              int     %8.0g                 Poisson(exp(.5 + .4*x1 - .2*x2 +
                                                .3*u))
ytob            double  %10.0g                max(0, y); left-censored Tobit
                                                outcome
-------------------------------------------------------------------------------
Sorted by: 

. xtset id t

Panel variable: id (strongly balanced)
 Time variable: t, 0 to 5
         Delta: 1 unit

. count if !missing(y)
  180
```

> `Sorted by:` 为空是**预期**的：`.dta` 未标记排序。已实测**行序不影响结果**——
> 不排序 / `sort id t` / `sort t id` 三种情况下 `e(b)` **逐位相同**：
>
> ```text
> unsorted       [.7355450088927706, -.6698748431243466, .8966002302839814]
> sorted id t    [.7355450088927706, -.6698748431243466, .8966002302839814]
> sorted t id    [.7355450088927706, -.6698748431243466, .8966002302839814]
> ```
>
> 因为 `xtset id t` 建立了面板索引，`xtgls` 取的是时间变量取值而非行序。

> 存储类型是刻意指定的：`id`/`t`/`yb`/`yc` 为 Stata `int`（16 位），其余为 8 字节 `double`。
> 若把 `yc` 写成 float 或把计数写成 `long`，读者拿到的是与捕获时不同的数据集。
> 文件格式为 **dta 114**（Stata 14+，UTF-8），StataNow 19.5 直接读取。

## 2.2 或从 CSV 读入

```stata
import delimited using "panel_data.csv", clear case(preserve) varnames(1) numericcols(_all)
xtset id t

describe, short
count if !missing(y)
```

```text
. describe, short

Contains data
 Observations:           180                  
    Variables:             9                  
Sorted by: id  t
     Note: Dataset has changed since last saved.

. count if !missing(y)
  180
```

## 2.3 如何从零重建这两个文件

```python
import numpy as np, pandas as pd

rng = np.random.default_rng(2026)      # RNG 调用顺序不可改动
n, T = 30, 6
rows = []
for i in range(n):
    u = rng.normal()                                   # 每组一个随机效应
    for t in range(T):
        x1 = rng.normal(); x2 = rng.normal(); z = rng.normal()
        y   = 1.0 + 0.8*x1 - 0.5*x2 + u + rng.normal(scale=0.5)
        yb  = int(y + rng.logistic() > 0.9)
        yc  = int(rng.poisson(np.exp(0.5 + 0.4*x1 - 0.2*x2 + 0.3*u)))
        rows.append((i, t, y, x1, x2, z, yb, yc, max(0.0, y)))
df = pd.DataFrame(rows, columns=["id","t","y","x1","x2","z","yb","yc","ytob"])

# CSV：全精度
df.to_csv("panel_data.csv", index=False, float_format="%.17g")

# DTA：整数列用 Stata int(16 位)，其余 double
for c in ("id", "t", "yb", "yc"):
    df[c] = df[c].astype(np.int16)
df.to_stata("panel_data.dta", write_index=False, version=114)
```

> 已核验：上述片段与仓库内两个文件**内容逐位一致**；`pd.read_stata` 回读的浮点列
> `max|diff| = 0.000e+00`（8 字节 double 无损）。

## 3. 完整 Stata 会话（命令与输出，单块逐字抄录）

下面这一段由 `retest/capture_xtgls_session.py` 驱动**实时 StataNow 19.5 (MP)**
原样转录：`use` 读 `.dta`、`xtset` 声明面板、`xtgls` 估计，各自的输出紧跟在提示符之后。

```text
. use "panel_data.dta", clear
(seed 2026, 30 panels x 6 periods)

. xtset id t

Panel variable: id (strongly balanced)
 Time variable: t, 0 to 5
         Delta: 1 unit

. xtgls y x1 x2, panels(correlated)

Cross-sectional time-series FGLS regression

Coefficients:  generalized least squares
Panels:        heteroskedastic with cross-sectional correlation
Correlation:   no autocorrelation

Estimated covariances      =       465          Number of obs     =        180
Estimated autocorrelations =         0          Number of groups  =         30
Estimated coefficients     =         3          Time periods      =          6
                                                Wald chi2(2)      =      73.79
                                                Prob > chi2       =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .735545   .1035763     7.10   0.000     .5325392    .9385508
          x2 |  -.6698748   .1293626    -5.18   0.000    -.9234208   -.4163288
       _cons |   .8966002   .0732371    12.24   0.000     .7530582    1.040142
------------------------------------------------------------------------------
Note: when the number of panels is greater than or equal to the number
      of periods, results are based on a generalized inverse of a
      singular matrix.
Note: you estimated at least as many quantities as you have observations.
```

`use` 回显的那行 `(seed 2026, 30 panels x 6 periods)` 是 `.dta` 里存的 **data label**，
不是行数——就是想让人一眼认出这是哪份数据。

`e(b)` 与 `e(V)` 全精度（`retest/capture_xtgls_eb.py`）：

```text
. matrix list e(b), format(%21.17f)

e(b)[1,3]
                      x1                    x2                 _cons
y1   0.73554500333377237  -0.66987481389134540   0.89660023036396375

. matrix list e(V), format(%21.17f)

symmetric e(V)[3,3]
                         x1                    x2                 _cons
   x1   0.01072804655812469
   x2  -0.00066268957224934   0.01673467710061849
_cons   0.00115896478278327   0.00058288666111137   0.00536366623506956

. ereturn list

scalars:
               e(rank) =  3
                 e(rc) =  0
                  e(N) =  180
                e(N_g) =  30
                e(N_t) =  6
              e(g_min) =  6
              e(g_avg) =  6
              e(g_max) =  6
               e(n_cf) =  3
               e(n_cv) =  465
               e(n_cr) =  0
            e(df_pear) =  -288
             e(N_miss) =  0
                 e(df) =  2
               e(chi2) =  73.78852764565286
```

> `e(df_pear) = -288` 是负数——即使按 Stata 自己的记账（`N - n_cv - n_cr - n_cf`，
> 465 个估计协方差对 180 个观测），这个配置本身也是不成立的。这是 §4 结论的又一旁证。

**上面这份输出可由 `panel_data.dta` 逐位重现**：实测 `x1` 相对差 7.6e-09
（即 Stata 自己打印 7 位时的舍入，`retest/verify_panel_dta_repro.py`；
CSV 路径 4.5e-09，`retest/verify_panel_csv_repro.py`）。

## 4. westata 的结果，以及为什么不是"换个广义逆就行"

## 4.1 westata 的完整结果与警告

```python
import warnings, pandas as pd, westata as ws
df = pd.read_stata("panel_data.dta")          # 与 Stata 读取的同一份文件
with warnings.catch_warnings():
    warnings.simplefilter("ignore")          # SingularSigmaWarning：见下方说明
    r = ws.PanelGls.from_formula("y ~ x1 + x2", df,
                                 entity="id", time="t",
                                 panels="correlated").fit()
print(r.params, r.bse)
```

逐项对照（westata 参数序为 `Intercept, x1, x2`，Stata 为 `x1, x2, _cons`）：

| 项 | westata | Stata（全精度） | 相对差 |
|---|---|---|---|
| `x1` 系数 | 0.600493613992 | 0.735545003334 | **1.84e-01** |
| `x2` 系数 | -0.528179102003 | -0.669874813891 | **2.12e-01** |
| `_cons` 系数 | 0.890365158309 | 0.896600230364 | 6.95e-03 |
| `x1` 标准误 | 0.2343452 | 0.1035763 | **1.26e+00** |
| `x2` 标准误 | 0.1978461 | 0.1293626 | **5.29e-01** |
| `_cons` 标准误 | 0.3212501 | 0.0732371 | **3.39e+00** |

westata 不会静默返回上述数字，而是抛出 `SingularSigmaWarning`（逐字，原文为单行，此处仅折行）：

```text
xtgls: the estimated Sigma is 30x30 but has rank 6, so it has no unique generalized inverse; results are based on a pseudo-inverse and are NOT uniquely determined. Stata reports the same condition as 'results are based on a generalized inverse of a singular matrix'. This happens when panels(correlated) is requested with fewer periods than panels (here 30 panels against 6 identifiable dimensions); use panels(heteroskedastic) or a design with more periods than panels.
```

## 4.2 已修复：Stata 用的是 `syminv`（对称 SWEEP），不是伪逆

> **本文原先把这一条判为"不可复现"，那个结论是错的。** 修正过程与实测证据见下，
> 保留原文是为了留下"为什么会错"的记录。

### 错在哪

`xtgls.ado:357` 写的是 `mat `Ei' = syminv(`E')`。`syminv()` 是 `invsym()` 的别名，
按帮助文件：正定时求普通逆；否则**逐行消去，直到对角项为零或负，这些行列整块置零**，
得到 **g2 广义逆**。它**不是** Moore–Penrose 伪逆——本包的旧实现用的正是 `pinv`。

我原来的"否证"论证是：把 Stata 的 b 代入"正规方程"，得分不为零。问题在于那组正规方程
用的是 **pinv**。于是该论证只证明了"pinv 与 Stata 不同"，而不是"任何广义逆都不行"。
这是**把比较基准的错误当成结论**——`error.md` 里记了这条坑。

### 现在的实测（30×6 参考面板，`retest/diag_xtgls_sweep.py`）

| 检验 | 结果 |
|---|---|
| `e(Sigma)` 与我们构造的 Σ | 差 **2.2e-15**（即 Σ 完全一致，分歧只在求逆） |
| Stata 的 `syminv(e(Sigma))` 保留的主元（1-based） | **3, 7, 15, 16, 21, 29** |
| 我们的 sweep 选出的主元 | 同上，**完全一致** |
| 用该 g2 逆走同一 GLS 累积 | `e(b)` 相对差 **4.4e-08**、`e(V)` **5.4e-07** |
| 穷举 `C(30,6) = 593,775` 个秩 6 主元集合 | **恰好 1 个**复现 Stata 的 b，就是这个 |
| Moore–Penrose 伪逆（旧实现） | 斜率差 **21%** |

最后两行是关键：主元集合是**被辨识出来的**，不是拟合出来的——如果很多集合都接近，
上面的一致就只是这份数据的巧合；实际只有一个，且正是 sweep 选中的那个。

### 修复后

`PanelGls` 改用 `[[syminv]]`（`estimators/panel_iv.py`），八个面板命令全部进入 Stata 打印精度：

| 命令 | 改前最大相对差 | 改后 |
|---|---|---|
| **`xtgls, panels(correlated)`** | **3.39** | **5.45e-07** |
| `xtlogit, pa` | 2.4e-07 | 2.44e-07 |
| `xtlogit, re` | 1.93 | 4.66e-07 |
| `xtprobit, re` | 1.98 | 7.08e-07 |
| `xtpoisson, re` | 0.97 | 1.61e-06 |
| `xtpoisson, fe` | 1.4e-05 | 4.75e-07 |
| `xttobit` | 13.2 | 2.28e-05（Stata 自身停止点） |
| `xtlogit, fe` | 3.4e-06 | 2.02e-07 |

保留下来的警告（措辞已改，不再说"伪逆/不唯一"）：

```text
xtgls: the estimated Sigma is 30x30 but has rank 6, so its inverse is not unique; results use
the same symmetric-sweep generalized inverse Stata's syminv() produces ('results are based on a
generalized inverse of a singular matrix'). This happens when panels(correlated) is requested
with fewer periods than panels (here 30 panels against 6 identifiable dimensions). Stata's own
manual notes T >= m is needed for VALID results, so prefer panels(heteroskedastic) or a design
with more periods than panels.
```

所以**现在没有任何面板命令不可复现**。本文保留作为该案例的完整记录与回归依据
（测试见 `tests/test_xtgls_rank_deficient_sigma.py`，含"恰好一个主元集合匹配"的守卫）。

## 5. 良态对照：同一数据、同一命令族，换成 `panels(heteroskedastic)`

这条**不是**不可复现项，列出它是为了界定问题只属于秩亏那一种情形。

```stata
. xtgls y x1 x2, panels(heteroskedastic)
```

```text
Cross-sectional time-series FGLS regression

Coefficients:  generalized least squares
Panels:        heteroskedastic
Correlation:   no autocorrelation

Estimated covariances      =        30          Number of obs     =        180
Estimated autocorrelations =         0          Number of groups  =         30
Estimated coefficients     =         3          Time periods      =          6
                                                Wald chi2(2)      =     350.25
                                                Prob > chi2       =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8879953   .0524004    16.95   0.000     .7852924    .9906982
          x2 |  -.3903095   .0463305    -8.42   0.000    -.4811156   -.2995034
       _cons |   .9419014   .0488571    19.28   0.000    .8461432     1.03766
------------------------------------------------------------------------------
```

westata 在同一数据上给出

| 项 | westata | Stata | 相对差 |
|---|---|---|---|
| `x1` | 0.8879953 / 0.0524004 | 0.8879953 / 0.0524004 | 8.7e-09 / 1.2e-07 |
| `x2` | -0.3903095 / 0.0463305 | -0.3903095 / 0.0463305 | 7.4e-08 / 3.4e-07 |
| `_cons` | 0.9419014 / 0.0488571 | 0.9419014 / 0.0488571 | 2.9e-08 / 6.4e-07 |

**系数与标准误全部到 Stata 打印精度**——秩不亏时 `Sigma` 可逆、估计量唯一，两边一致。
问题严格限于 `T < m` 的秩亏情形。

## 6. 复现命令一览

```bash
# 1) 生成数据文件（.dta 为推荐载体，同时产出全精度 CSV）
.venv/Scripts/python.exe retest/dump_panel_dta.py
.venv/Scripts/python.exe retest/dump_panel_csv.py

# 2) 送入 Stata 重跑并逐位比对（两条路径均已验证通过）
.venv/Scripts/python.exe retest/verify_panel_dta_repro.py    # use panel_data.dta
.venv/Scripts/python.exe retest/verify_panel_csv_repro.py    # import delimited panel_data.csv

# 3) 抓取 Stata 的全精度 e(b)/e(V)/ereturn list（本文 §3 的出处）
.venv/Scripts/python.exe retest/capture_xtgls_eb.py

# 4) 证明 Stata 自身 RNG 无法复现该数据（说明为何用数据文件而非 .do 生成）
.venv/Scripts/python.exe retest/build_panel_in_stata.py

# 5) 穷举广义逆候选（本文 §4.2 的出处）
.venv/Scripts/python.exe retest/diag_xtgls_ginv.py
.venv/Scripts/python.exe retest/diag_xtgls_search.py
```
