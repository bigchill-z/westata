# westata 线性/IV、后估计与因果命令审计报告（StataNow 19.5 MP 对照）

> 被测版本：`pyproject.toml = 0.6.14`（含未提交改动）；基准：本机 `D:\Program Files\StataNow19`，`c(stata_version)=19.5`, edition `mp`（`NONEXACT_REPLICATION.md:3-4`）。
> 全部脚本与输出均**逐字摘自** `evidence/stata_complete_output.txt`（26 节完整自包含 Stata 块 + 完整真实输出），未做任何改写或补造；没有捕获输出的项明确标注，不伪造。
> 判定口径：A ≤1e-9（机器精度）；B ≤1e-6；C ≤1e-3；D ≤1e-2；E >1e-2（`retest/REPORT.md:29-40`）。证据等级 E3=可重放机器精度、E2=有界可测差异、E1=实质差异或无 Stata 参照（`tests/conformance/registry.yml:4-24`）。

---

## 1. 线性 / IV

### ivregress gmm / 2sls（含 robust SE 历史差距、HC0/HC1、CR0/CR1、e(df_r) 语义）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:57-67`（节标题 `"ivregress 2sls / gmm (exact reference)"`，逐字）：

```stata
clear
set seed 1
set obs 500
gen double z1 = rnormal()
gen double z2 = rnormal()
gen double u = rnormal()
gen double x = z1 + z2 + u
gen double y = 2*x + rnormal()
ivregress 2sls y (x = z1 z2)
ivregress gmm y (x = z1 z2)
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:68-100`，逐字：

```text
Number of observations (_N) was 0, now 500.

Instrumental-variables 2SLS regression            Number of obs   =        500
                                                   Wald chi2(1)    =    4190.99
                                                   Prob > chi2     =     0.0000
                                                   R-squared       =     0.9257
                                                   Root MSE        =     .98971

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
           x |   2.043606   .0315674    64.74   0.000     1.981735    2.105477
       _cons |   .0137438   .0442716     0.31   0.756     -.073027    .1005145
------------------------------------------------------------------------------
Endogenous: x
Exogenous:  z1 z2

Instrumental-variables GMM regression             Number of obs   =        500
                                                   Wald chi2(1)    =    4105.88
                                                   Prob > chi2     =     0.0000
                                                   R-squared       =     0.9257
GMM weight matrix: Robust                         Root MSE        =     .98945

------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
           x |   2.040998   .0318522    64.08   0.000     1.978569    2.103428
       _cons |   .0150897   .0441639     0.34   0.733    -.0714699    .1016492
------------------------------------------------------------------------------
Endogenous: x
Exogenous:  z1 z2
```

- **IV 语义背景（HC0 vs HC1）** —— `regress, vce(robust)` 完整证据，取自 `evidence/stata_complete_output.txt:31-51`：

```stata
clear
sysuse auto, clear
regress mpg weight foreign, vce(robust)
```

```text
(1978 automobile data)

Linear regression                               Number of obs     =         74
                                                 F(2, 71)          =      73.81
                                                 Prob > F          =     0.0000
                                                 R-squared         =     0.6627
                                                 Root MSE          =     3.4071

------------------------------------------------------------------------------
             |               Robust
         mpg | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0065879   .0005462   -12.06   0.000     -.007677   -.0054988
     foreign |  -1.650029   1.132566    -1.46   0.150    -3.908301    .6082424
       _cons |    41.6797   1.797553    23.19   0.000     38.09548    45.26392
------------------------------------------------------------------------------
```

- **westata 结果 / 差距**：
  - GMM 默认两步稳健 SE **现为机器精度**：`tests/conformance/registry.yml:918-928` 记录 `ivregress gmm y x (endog = z1 z2)` 800 obs，Stata `_b[endog]=2.0329648694426172`, `_se[endog]=.034610475593064904`，westata `b gap 0, se gap 0`，`_se[x] gap 1.4e-17`, `_se[_cons] gap 6.9e-18`，等级 E3。
  - 历史差距（**已被推翻，勿再引用**）：旧结论称 GMM robust SE 差 2.9e-2、归因“两步权重矩阵构造不同”（`retest/REPORT.md:324`）；独立复测证明真实原因是把 HC1 当成了 Stata 默认 robust（Stata IV 默认 = HC0），按 `vce(robust) ↔ HC0` 映射后差 8.15e-16，GMM 两步 `e(V)` 全矩阵 4.4e-15 —— “估计量实现是对的，差距是 VCE 标签映射错”（`retest/REPORT.md:88-102`、`retest/FIX_REPORT.md:22-25`）。
  - HC0/HC1/CR0/CR1 精确对应（`src/westata/estimators/iv.py:55-70`）：IV 的 `vce(robust)` = **HC0**（westata `HC0` 差 6.1e-15），`vce(robust), small` = **HC1**（westata `HC1` 差 6.0e-15）；按文档选 HC1 会系统性偏大 `sqrt(N/(N-K)) = 1.0109`。`vce(cluster)` = **CR0** 对 2sls/liml/gmm 三者（`iv.py:70`）；历史缺陷 `IVLIML` cluster 恒加 CR1、SE 差 4.53e-2，已修到 1.1e-14（`retest/FIX_REPORT.md:23, L2`）。`gmm, vce(cluster)` 未聚类权重矩阵 W 使点估计差 3.58e-2，已修到 4.6e-16（`FIX_REPORT.md:24, L3`）。`regress` 恰好相反：`regress, vce(robust)` 是 HC1（`registry.yml:39-48`）。
  - **刻意保留的语义偏差**：无 `small` 时 Stata 的 `e(df_r)=.`（缺失哨兵 8.99e307），westata 存 `N`，理由是该槽位同时是推断自由度 `df_resid`，填缺失会让 p 值与 CI 静默变 NaN（`retest/FIX_REPORT.md:120`、`NONEXACT_REPLICATION.md:105`）。
  - 基础 2sls/liml 全矩阵机器精度：`registry.yml:72-80`（2sls 系数 7.8e-15、SE 7.5e-15/1.6e-14/1.9e-14）、`registry.yml:908-916`（liml 参数与 SE 均 3.7e-16）。
- **根因**：三点均非估计量算术错误，而是 Stata 的 VCE 语义映射：IV 默认 robust 是 HC0（不同于 OLS 的 HC1）、cluster 是 CR0；GMM 的 W 用初始 2SLS 残差而 S 用 GMM 残差（`registry.yml:925`），`linearmodels` 用单一权重矩阵会给出另一套合法但不同的 SE。`e(df_r)` 是 API 概念合并导致的刻意差异。
- **证据等级 / 可引用性**：**E3**（`registry.yml:918`，2sls `:72`，liml `:908`），非稳健/robust/cluster 均可按机器精度引用；唯一不可逐字对齐的是 `e(df_r)` 槽位（文档化偏差，`FIX_REPORT.md:120`）。前述 2.9e-2 与 CR1 差距是**过期快照**，禁止引用。

### margins（AME 固定步长导数，现已修复）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1469-1475`（节 `"margins / nlcom (interval convention)"`，逐字）：

```stata
clear
sysuse auto, clear
regress price weight foreign
nlcom _b[weight]/_b[foreign]
logit foreign weight
margins, dydx(weight)
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1476-1532`，逐字：

```text
(1978 automobile data)

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     35.35
       Model |   316859273         2   158429637   Prob > F        =    0.0000
    Residual |   318206123        71  4481776.38   R-squared       =    0.4989
-------------+----------------------------------   Adj R-squared   =    0.4848
       Total |   635065396        73  8699525.97   Root MSE        =      2117

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   3.320737   .3958784     8.39   0.000     2.531378    4.110096
     foreign |   3637.001    668.583     5.44   0.000     2303.885    4970.118
       _cons |  -4942.844   1345.591    -3.67   0.000    -7625.876   -2259.812
------------------------------------------------------------------------------

       _nl_1: _b[weight]/_b[foreign]

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |    .000913   .0001355     6.74   0.000     .0006475    .0011786
------------------------------------------------------------------------------

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -30.669507  
Iteration 2:  Log likelihood = -29.068209  
Iteration 3:  Log likelihood = -29.054005  
Iteration 4:  Log likelihood = -29.054002  
Iteration 5:  Log likelihood = -29.054002  

Logistic regression                                     Number of obs =     74
                                                         LR chi2(1)    =  31.96
                                                         Prob > chi2   = 0.0000
Log likelihood = -29.054002                             Pseudo R2     = 0.3548

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0025874   .0006094    -4.25   0.000    -.0037817    -.001393
       _cons |   6.282599   1.603967     3.92   0.000     3.138882    9.426316
------------------------------------------------------------------------------

Average marginal effects                                    Number of obs = 74
Model VCE: OIM

Expression: Pr(foreign), predict()
dy/dx wrt:  weight

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0003248   .0000258   -12.58   0.000    -.0003755   -.0002742
------------------------------------------------------------------------------
```

- **westata 结果 / 差距**：
  - 历史缺陷（2026-10-24 独立复测）：logit 的 AME **标准误**相对差 7.1e-3（全样本）/ 5.4e-2（`at(mpg=20)`），`margins.py::_statistic_and_gradient` 用**固定 h=1e-6 中心差分**；步长扫描 `h=1e-3→4.9e-6, 1e-6→7.1e-3, 1e-8→0.70`，误差随 h 减小反而变大（`retest/REPORT.md:256`、`retest/REPORT.md:335` 推翻旧 E3 结论）。
  - **已修复**：改用解析 `AME_j=mean g'(η)b` 与 `dAME/db`（logit/probit/poisson/nbreg/xb 闭式；无闭式者用 `h=eps^(1/4)·max(1,|v|)` 自适应差分 + Richardson，`src/westata/postestimation/margins.py:516-621`）；修复后 AME 差 **6.4e-11 / 3.0e-10**（`retest/FIX_REPORT.md:55, M1`）。`registry.yml:830-840` 原记 AME 1.6e-7、SE 5.2e-6，评级 E3；修复后属机器精度等级。
  - 引用上注意：以上 logit `margins, dydx(weight)` 的 Stata 数值是 `-.0003248 (se .0000258, z -12.58, CI [-.0003755,-.0002742])`，westata 已对齐；旧版“微分 xb 而非响应”会 4.38 倍过大（`registry.yml:840`）。
- **根因**：固定步长差分在概率约 0.1 处做 `p(x+h)-p(x-h)` 时有效数字相消；解析响应尺度导数不存在此问题，且 Stata 的 `r(Jacobian)` 就是该闭式（`margins.py:539-541`）。
- **证据等级 / 可引用性**：**E3**（`registry.yml:830`；修复后 `FIX_REPORT.md:55` 达 6.4e-11），AME、SE、z、CI 均按机器精度可引用。

### nlcom（z 区间 vs t 区间）

- **Stata 脚本（含取数）**：与 margins 同一完整脚本，逐字复制（`evidence/stata_complete_output.txt:1469-1475`）：

```stata
clear
sysuse auto, clear
regress price weight foreign
nlcom _b[weight]/_b[foreign]
logit foreign weight
margins, dydx(weight)
```

- **Stata 完整输出（StataNow 19.5 MP 实测）**：即上一节完整输出块（`evidence/stata_complete_output.txt:1476-1532`）；与 nlcom 直接相关的完整片段为：

```text
       _nl_1: _b[weight]/_b[foreign]

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |    .000913   .0001355     6.74   0.000     .0006475    .0011786
------------------------------------------------------------------------------
```

- **westata 结果 / 差距**：
  - `tests/conformance/registry.yml:171-184`：`nlcom` 等级 **E2**，`retest_gap` 记“独立 386 点扫描 E3→E2；worst tier C，4 行”（例 `nlcom: ratio _b[weight]/_b[foreign] (z interval after regress)`）。数值事实：`nlcom exp(_b[x1]) after regress` Stata `7.298097, se .3291511, CI [6.652973,7.943221]`；westata 用 delta 法 `G V G'` 中心差分给出相同点估计与 SE（`registry.yml:176-179`）。
  - 区间约定：**Stata 的 nlcom 总用 z / 正态区间，即使在 regress 之后** —— `[6.652973,7.943221] = est ± 1.959964·se`，若用 t(196) 则为 `[6.648965,7.947229]`（`registry.yml:182`、`src/westata/postestimation/nonlinear.py:669-683`）。westata 现在跟随 Stata：`is_z = df is None`（不传 df 时始终 z），传 `df(#)` 才切 t（`nonlinear.py:685-686`）。早期版本用模型的 t 分布是错的（`registry.yml:182`）。
  - 独立复测的表述修正：“westata identical”反了 —— westata 精确等于解析 delta 方法，Stata 自身的 CI 偏约 2e-6（`retest/REPORT.md:339`）。因此这是**约定已对齐、Stata 侧有末位差异**的 E2，不是 westata 算错。
- **根因**：Stata `nlcom` 把非线性组合视为 Wald z 检验（不继承估计模型的 t 自由度），而 `lincom` 继承模型分布；westata 曾混用 t，现按 `df()` 显式区分。
- **证据等级 / 可引用性**：**E2**（`registry.yml:172`，4 行 tier C）。点估计、SE、z、p、区间约定可引用；不要声称“与 Stata 逐位一致”（Stata 自身 delta CI 有 ~2e-6 偏移，`retest/REPORT.md:339`）。

---

## 2. 后估计行为差异（test / lincom / lrtest / hausman）

### test / lincom / lrtest / hausman（行为）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1538-1546`（节 `"test / lincom / lrtest / hausman (behavior)"`，逐字）。注意该节脚本**没有调用 lrtest**，结尾 `hausman ols .` 给出 Stata 的拒绝信息：

```stata
clear
sysuse auto, clear
regress price weight mpg
test weight mpg
lincom weight - mpg
quietly regress price weight foreign
estimates store ols
hausman ols .
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1547-1578`，逐字：

```text
(1978 automobile data)

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     14.74
       Model |   186321280         2  93160639.9   Prob > F        =    0.0000
    Residual |   448744116        71  6320339.67   R-squared       =    0.2934
-------------+----------------------------------   Adj R-squared   =    0.2735
       Total |   635065396        73  8699525.97   Root MSE        =      2514

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   1.746559   .6413538     2.72   0.008      .467736    3.025382
         mpg |  -49.51222   86.15604    -0.57   0.567    -221.3025     122.278
       _cons |   1946.069    3597.05     0.54   0.590    -5226.245    9118.382
------------------------------------------------------------------------------

 ( 1)  weight = 0
 ( 2)  mpg = 0

       F(  2,    71) =   14.74
            Prob > F =    0.0000

 ( 1)  weight - mpg = 0

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         (1) |   51.25878   85.63919     0.60   0.551    -119.5009    222.0185
------------------------------------------------------------------------------
the two models need to be different
```

- **westata 结果 / 差距**（逐命令）：
  - **test**：E3，`registry.yml:118-128`；Stata 全精度 `r(F)=14.739815385384107, r(df)=2, r(df_r)=71`，westata gap 1.6e-14。旧 E2 标签源于拿打印值 F(2,71)=14.74 对比，是对参照的误用，不是实现缺陷。
  - **lincom**：E3，`registry.yml:129-139`；`lincom weight - mpg` 全精度 `r(estimate)=51.25878...` 等，gap 7.7e-13 / 4.7e-13；`lincom 2*mpg + weight` gap 1.5e-12 / 9.4e-13。历史行为差：旧版拒绝裸常数项（Stata 返回 14.94），已修到 1.8e-15（`retest/FIX_REPORT.md:58, M4`）。
  - **lrtest**：`registry.yml:197-205` 记 E3，Stata `LR chi2(2)=300.40` 与 westata 一致；`df=0`（相同模型）**历史行为差**：旧 westata 返回 `p=1.0`，Stata 硬报错 **r(498)**；非嵌套旧 westata 拒绝、Stata 接受并返回负 LR。现已在 0.6.14 对齐：`src/westata/postestimation/modeltests.py:551-567` 抛 `ConsistencyError`（r(498)），`modeltests.py:584-607` 对非嵌套给出负统计量（实测 −2.6835, p=1）（`retest/FIX_REPORT.md:59, M5`、`NONEXACT_REPLICATION.md:110`）。本项无独立捕获输出（证据节未含 lrtest 调用），数字取自 registry/REPORT 而非伪造。
  - **testnl（相关超集行为）**：westata 接受逗号/空格联合约束，StataNow 19.5 对同样写法报 **r(198)**（`retest/REPORT.md:263`、`retest/REPORT.md:336`、`NONEXACT_REPLICATION.md:109`）——这是**反向不兼容**：westata 是 Stata 语法的超集，从 westata 移植到 Stata 会失败。证据节也未含 testnl 输出。
  - **hausman**：`registry.yml:207-215` 记 E3（40×6 面板 `chi2(2)=0.23, p=0.8923`；westata `0.2280, p=0.8923`）；默认排除常数、非正定差用广义逆 + RuntimeWarning。**clamp 的历史与当前状态必须分开**：旧版无条件把负统计量夹到 0（`retest/FIX_REPORT.md:111,126`、`NONEXACT_REPLICATION.md:107` 仍记为“刻意 clamp 到 0，Stata 打印 −2.35”），但当前源码已改为**只清除舍入量级的负值**，实测非正定时报告 Stata 的 `chi2(2) = -2.35424271822838, p=1`（`src/westata/postestimation/modeltests.py:917-930, 1065-1073`）。因此“hausman clamp”是**已修正的历史缺陷**；文档快照与源码存在不一致，以源码为准。另 `hausman ols .` 在 Stata 报 “the two models need to be different”（证据输出末行），westata 对同一模型返回 `statistic=0, p=1`（`modeltests.py:1078-1086, 1098-1112`）——这是不可由 Stata 达到的 API 状态。
- **根因**：这些不是算术错误，而是“参照/语法/API 语义”问题：E2 标签来自拿打印值而非 `r()`/`e()` 全精度比对；testnl 是解析器超集；lrtest 的 df=0 与非嵌套是 Stata 的显式拒绝语义；hausman 的非正定二次型曾被无条件夹零。
- **证据等级 / 可引用性**：test/lincom/lrtest/hausman 统计量均 **E3**（`registry.yml:118,129,197,207`）可机器精度引用；行为差异（testnl 超集、lrtest df=0、hausman 历史 clamp）按上述文件行号引用，**不要把 clamp 当作当前行为**。

---

## 3. 因果推断

### teffects nnmatch（AI-robust SE 5.1–7.1% 差距，biasadj() 不支持）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1378-1386`（节 `"teffects nnmatch (AI-robust SE)"`，逐字）：

```stata
clear
set seed 20261038
set obs 400
gen double x1 = rnormal()
gen double x2 = rnormal()
gen byte t = (x1 + x2 + rnormal() > 0)
gen double y = 2 + 2*x1 + x2 + t + rnormal()
teffects nnmatch (y x1 x2) (t), nneighbor(1)
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1387-1401`，逐字：

```text
Number of observations (_N) was 0, now 400.

Treatment-effects estimation                   Number of obs      =        400
Estimator      : nearest-neighbor matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Distance metric: Mahalanobis                                  max =          1
------------------------------------------------------------------------------
             |              AI robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATE          |
           t |
   (1 vs 0)  |   1.547448   .1833598     8.44   0.000     1.188069    1.906826
------------------------------------------------------------------------------
```

- **westata 结果 / 差距**：
  - `tests/conformance/registry.yml:661-673`：等级 **E1**；600 obs 例 Stata ATE `2.4958995091937606`, SE `.10627231325063335`，westata ATE gap **3.6e-15（点估计精确）**，SE `0.10458249615030689`，相对差 **1.59e-2**；`retest_gap` 记 E2→E1，worst tier E，3 行。
  - 独立复测（`retest/REPORT.md:234`）实测 SE 差 **5.09% / 4.53% / 16.3%**（三个规格）；`NONEXACT_REPLICATION.md:24` 给全精度对照：Stata ATE `1.971774290578732`, AI-robust SE `0.1199330970504258`（N=400, n1=205, n0=195）；westata b `1.971774290578733`（rel 4.5e-16），SE `0.11383146295432885`（rel **5.1e-2**）；`nneighbor(3)` SE rel 4.5e-2；**ATET SE rel 7.1e-2**。README 汇总最差 7.1e-2（`README.md:364`）。
  - 附带缺陷：旧版 ATET 的 SE 与 ATE 的 SE **逐位相同**（`share0=share1=1`，ATET 方差未单独估计，`retest/REPORT.md:234`），已部分修到比值 1.109（Stata 1.133），但 SE 仍 1.0e-1（`retest/FIX_REPORT.md:51, S4`）。
  - **`biasadj()` 明确不支持**：`fit()` 无此参数，属能力缺口（`retest/FIX_REPORT.md:141`、`README.md:375`、`NONEXACT_REPLICATION.md:135`）。
  - 手册依据（`registry.yml:668-669`）：`[CAUSAL] teffects nnmatch` Methods and formulas p.12 给出 `xi²_ti = Σ_j w_j (y_j - ybar_Ψi)²/(Σ_j w_j - 1)`，并声明“默认稳健 SE 用两个匹配（`vce(robust, nn(2))`）”。五种方差变体实测 A–E 分别 0.4548 / 0.10222 / 0.10458 / 0.10780 / 0.07395，选 C 最接近。
- **根因**：剩余差距在编译 Mata —— `_matchnn_estimates` 是 `lmataado.mlib` 中的字节码，符号表可读（含 `_matchnn_biasAdjustedMeans`, `__matchnn_lsfit`, `_matchnn_indices`, `_matchnn_neighbors`, `_matchnn_scaleVariables`, `_matchnn_estimates`）但算术不可读，残差也可能是距离或并列处理差异（`registry.yml:672`）。不是“近似公式没调好”：约十五次从记忆里换 `sigma²(X_i)` 公式的尝试全部失败，读手册才确定默认 nn(2)（`registry.yml:672`）。
- **证据等级 / 可引用性**：**E1(b)**（`registry.yml:662`）——有 Stata 参照且差距已记录，但无法归因到可验证实现。点估计可引用；**SE/z/p/CI 不可声称精确**，引用时必须标注 5–7% 差距。本条无 `biasadj()` 能力。

### teffects psmatch, atet（方差：历史差距 → 0.6.14 已精确）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1407-1415`（节 `"teffects psmatch atet (variance)"`，逐字）：

```stata
clear
set seed 20261040
set obs 445
gen double x1 = rnormal()
gen double x2 = rnormal()
gen byte treat = (x1 + x2 + rnormal() > 0)
gen double y = 1 + 2*x1 + x2 + 2*treat + rnormal()
teffects psmatch (y) (treat x1 x2), atet
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1416-1430`，逐字：

```text
Number of observations (_N) was 0, now 445.

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: logit                                        max =          1
------------------------------------------------------------------------------
             |              AI robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   2.282251   .2530473     9.02   0.000     1.786288    2.778215
------------------------------------------------------------------------------
```

- **westata 结果 / 差距（历史与当前必须分开陈述）**：
  - **历史**：0.6.11 首次给出 ATET 的 AI-robust SE，18 份无并列小样本上 `scale=1.000000`，但 `nsw_dw`(445) 差 1.0%、`nsw_dw+cps_controls`(16177) 差 0.38%（`CHANGELOG.md:94-134`）；0.6.12 修两处数值缺陷（V_gamma 病态条件数 ~5e9、`c_delta2` 塌到 1e-30）后，调整项“改进小样本 5 倍、大样本恶化 7 倍”，故默认不施加，`variance_matches_stata=False`（`CHANGELOG.md:54-90`）。0.6.13 证明已实现的是 Stata 的 `nocorrection` 分支（seed 200/201/205/208 的 nocorrection 完全吻合），默认分支修正项符号跨数据翻转（−4666.31/+386.99/−1029.70/0.00；nsw_dw −7542.74），`variance_matches_stata` 仍 False（`CHANGELOG.md:10-50`）。`options.md:25-188` 完整记录了第 5–8 轮证伪过程（远点实验、`K²−K'` 被证伪、`base=ssd/N1²` 曾被误判等）。
  - **当前（0.6.14，SOLVED，不再是 gap）**：`options.md:189-243` 记 **A2 结论：已解决**，ATET 稳健方差两个分支均精确复现 StataNow 19.5：

    | 数据 | `nocorrection` | Stata | 默认分支 | Stata |
    |---|---|---|---|---|
    | `nsw_dw`（445 行） | **518,447.22** | 518,447.22 | **510,904.48** | 510,904.48 |
    | seed 200（20 行） | **14,100.9937** | 14,100.9937 | **9,434.6840** | 9,434.6840 |

    点估计同样精确：`nsw_dw` 上 `2639.864555`（Stata `2639.8646`），seed 200 上 `295.430435`。`variance_matches_stata` 现为 **`True`**（`options.md:239-243`）。`NONEXACT_REPLICATION.md:33` 明确标注：“本项在 0.6.14 已解决，README 的 2.8e-2 是旧快照”。
  - 两处根因（`options.md:200-216`）：① 重复匹配修正项应为 `k²−k'`（`K'_j` 是 `(1/|匹配集|)²` 权重之和），不是 `K_j²−K_j`，二者只在无并列时相等 —— 这正是旧式在连续协变量设计上精确、在 `nsw_dw`（336/445 并列）低 3.4324% 的原因；② `∂δ/∂γ` 的 `J^X_L(i)` 用**原始协变量欧氏距离**而非马氏距离，否则 nsw_dw 调整项从 −7542.74 翻成 +2126（符号错）。
  - 现状提醒：`README.md:373` 仍写 “psmatch 2.8e-2 / SE only”——这是 0.6.14 之前的**过期快照**，引用时以 `options.md:189-243` 与 `NONEXACT_REPLICATION.md:33` 为准。
- **根因**：历史差距是并列（ties）下的重复匹配权重定义错与邻域距离度量错；0.6.14 已按 Abadie–Imbens 原式修正，故不再是未解决缺陷。
- **证据等级 / 可引用性**：**现为 E3 级可引用**（`options.md:189-243` 两份数据、两个分支逐位精确，`variance_matches_stata=True`）；**不要再把它列入“不能精确复刻”清单**。证据输出块中的 445 观测示例 Stata `ATET=2.282251 (se .2530473)` 是 0.6.14 可对齐的同类规格。

### estat granger after didregress（统计量差距）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1584-1594`（节 `"estat granger after didregress (statistic gap)"`，逐字）：

```stata
clear
set seed 20261041
set obs 1600
gen int unit = ceil(_n/8)
gen int period = 1 + mod(_n-1, 8)
gen byte treated = (unit > 100) & (period >= 4)
gen double x1 = rnormal()
gen double y = 1 + x1 + treated + rnormal()
didregress (y x1) (treated), group(unit) time(period)
estat granger
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1595-1632`，逐字：

```text
Number of observations (_N) was 0, now 1,600.

Treatment and time information

Time variable: period
Control:       treated = 0
Treatment:     treated = 1
-----------------------------------
             |   Control  Treatment
-------------+---------------------
Group        |
        unit |       100        100
-------------+---------------------
Time         |
     Minimum |         1          4
     Maximum |         1          4
-----------------------------------

Difference-in-differences regression                     Number of obs = 1,600
Data type: Repeated cross-sectional

                                  (Std. err. adjusted for 200 clusters in unit)
------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
     treated |
   (1 vs 0)  |   1.062484   .1068669     9.94   0.000      .851747    1.273221
------------------------------------------------------------------------------
Note: ATET estimate adjusted for covariates, group effects, and time effects.

Granger causality test
H0: No effect in anticipation of treatment

F(2, 199) =   0.39
 Prob > F = 0.6764
```

- **westata 结果 / 差距**：
  - 上述捕获输出的统计量是 **F(2, 199)=0.39, p=0.6764**（1600 obs、200 组 × 8 期）。用户关注的“**F=0.38 vs 0.59**”出自**另一个夹具**（60 组 × 15 期、20 组处理、t=8 起处理）：Stata `F(6,59)=0.38, p=.8886`，westata `F=0.59`（差 0.21，最差 **5.5e-1**），**自由度 (6,59) 精确**（`GAP_REGISTER.md:104`、`README.md:372`、`NONEXACT_REPLICATION.md:32`、`CHANGELOG.md:625-630`）。两个夹具不要混为一谈；本条按证据节完整给出 1600-obs 的捕获输出，0.38/0.59 的差距数字按其独立出处引用。
  - 回归构造正确：`_did_test.ado:212-235` 的每个预处理期安慰剂列 `F_t=(timevar>=t) if treat==1`，保留 `i.timevar`、`i.treatpost`、组效应吸收（`src/westata/estimators/did.py:1602-1613, 1664-1675`）；自由度与 p 值口径已测（`GAP_REGISTER.md:104`）。
  - 更深一层的归因（`docs/OPTION_COVERAGE_AUDIT.md:842`）：`_did_test.ado:236-241` 用 `vce_hc2_bias 1.treatpost, idcluster(panelvar)`，而 `DIDRegress.fit(cov_type="hc2")` 本包**不支持**（`ValueError`），故缺口是 `cov_type="hc2"` 本身；`vce_hc2_bias.ado:189` 的核心是 Mata 函数 `vce_hc2_bias`，同样不可读。安慰剂构造与两个自由度已验证正确。
- **根因**：剩余统计量残差在编译 Mata 的 `_abs_hat_correct`（定义位于 `lmataado.mlib`）/`vce_hc2_bias`，连安慰剂回归都复刻了也无法从源码重建其算术（`README.md:372`、`CHANGELOG.md:629-630`）。
- **证据等级 / 可引用性**：**E2 有界可测但不可归因**（最差 5.5e-1，`README.md:372`）；**回归 ATET、自由度、p 值量级可参考，Granger 统计量本身不可引用为 Stata 等价**。

### permute（Monte-Carlo p 值）

- **Stata 脚本（含取数）** —— `evidence/stata_complete_output.txt:1436-1442`（节 `"permute (monte-carlo p)"`，逐字）：

```stata
clear
set seed 20261039
set obs 200
gen double x = rnormal()
gen double y = 0.2*x + rnormal()
permute y _b[x], reps(100) nodots: regress y x
```

- **Stata 完整输出（StataNow 19.5 MP 实测）** —— `evidence/stata_complete_output.txt:1443-1464`，逐字：

```text
Number of observations (_N) was 0, now 200.

Monte Carlo permutation results                    Number of observations = 200
Permutation variable: y                            Number of permutations = 100

      Command: regress y x
        _pm_1: _b[x]

-------------------------------------------------------------------------------
             |                                               Monte Carlo error
             |                                              -------------------
           T |    T(obs)       Test       c       n      p  SE(p)   [95% CI(p)]
-------------+-----------------------------------------------------------------
       _pm_1 |  .2173626      lower     100     100 1.0000  .0000  .9638 1.0000
             |                upper       0     100  .0000  .0000  .0000  .0362
             |            two-sided                  .0000  .0000      .      .
-------------------------------------------------------------------------------
Notes: For lower one-sided test, c = #{T <= T(obs)} and p = p_lower = c/n.
       For upper one-sided test, c = #{T >= T(obs)} and p = p_upper = c/n.
       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.
```

- **westata 结果 / 差距**：
  - `tests/conformance/registry.yml:804-816`：等级 **E1**，tolerance 5.0e-1；`retest_gap` 记“独立 386 点扫描 E2→E1，worst tier E，3 行”（例 `permute: Monte Carlo p-value across 6 seeds (weak effect, 400 reps)`，param_rel 1.21e-2）。最差 6 个 seed 的 p 值差 **1.21e-2**（`README.md:367`、`NONEXACT_REPLICATION.md:27`）；未置换统计量吻合到 2.80e-15。
  - 生成器已正确：Stata 的 MT19937-64 已实现并以 `[R] set seed` 文档参考值验证（`registry.yml:811-815`）；但 **shuffle order 由 Stata 内部例程决定、调用序列未公开**，同一 seed 不产生同一排列。由于 p 值依赖置换统计量的经验分布，结果统计等价且含义锚定到正确 RNG，但无法逐格对比（`registry.yml:815`）。与 `bootstrap` 的对比：bootstrap 在同期由 E2 升 E3，恰因其 shuffle 顺序在 `bsampl_w.ado` 中有文档（`registry.yml:815`）。
- **根因**：随机流正确、置换调用序列不可读；这是诚实的能力边界，不是“随机所以不可能”的借口 —— 同一团队的 bootstrap 已证明可逐位复现（`registry.yml:802`）。
- **证据等级 / 可引用性**：**E1(a)**（`registry.yml:805`）；p 值只能按分布/显著性结论使用，**不可引用为与 Stata 同 seed 逐值一致**。

---

## 4. 无实时捕获输出的项（明确不伪造脚本/输出）

> 以下各项在 `evidence/stata_complete_output.txt` 的 26 节中**没有对应的 Stata 脚本/输出节**。按要求：本项无实时捕获输出（无 Stata 数值参照/图形不做）。只给 registry 笔记与文件行号，逐字引用其 `notes`/`retest_gap`，不编造 Stata 数字。

### estat weakrobust（CLR 拒绝）

- **本项无实时捕获输出（无 Stata 数值参照/图形不做）**。
- registry 笔记：`tests/conformance/registry.yml:1103-1113`：`level: E1`, tolerance 1.0e-12；依据 `ivregress_postestimation.sthlp:364-375`（恰好识别用 Anderson–Rubin、过度识别用 CLR）；不变量 `test_estat_weakrobust` 由两次 OLS 的受限/非受限 F 重建 AR 统计量，1e-10 吻合，betanull 设为估计值时统计量恰为 0。
- 关键笔记（`:1113` 逐字）：“E1，而且只是命令的一部分：Anderson–Rubin 已实现，CLR 被拒绝。AR 被选中是因为它是闭式受限 F 检验……CLR 需要 Moreira 条件似然比，通过在 nuisance 参数网格上模拟获得，而 Stata 的实现是编译内置、无 ado/base 源码。过度识别模型默认拒绝而非在 CLR 名下跑 AR——Stata 默认那里是 CLR，报一个不同检验在这个名字下比拒绝更糟。E1(a)：AR 统计量没有 Stata 数字，CLR 被拒绝。”

### estat moran（可能与 Stata 不同）

- **本项无实时捕获输出（无 Stata 数值参照/图形不做）**。
- registry 笔记：`tests/conformance/registry.yml:1080-1090`：`level: E1`；依据 Moran (1950) 与 Cliff & Ord (1981)：`I=(n/S0)(e'We)/(e'e)`, `E[I]=-1/(n-1)`，随机化方差由权重矩 S0/S1/S2 与残差峰度得到；不变量测试 1e-12 重建 I/E[I]/sd[I]，重复 errorlag() 矩阵按求和组合。
- 关键笔记（`:1090` 逐字）：“E1，而且这一条完全没有对 Stata 验证。`estat_moran.sthlp:56-59` 指向未收录在帮助文件中的 'Methods and formulas' 节，ado/base 里也没有 `estat_moran.ado`——算术是编译内置。因此 Stata 的 `r(chi2)` 约定无法从本地证据复现，实现的是标准随机化 Moran 检验。其 p 值对‘无空间相关’精确，但**可能与 Stata 的数字不同**。该包也没有 spmatrix/spset 工具链，权重矩阵必须由调用者提供。记为 E1 而非省略，以保持差距可审计。”

### estat szroeter / esize / auc / mundlak（E1，无 Stata 数字）

- **本项无实时捕获输出（无 Stata 数值参照/图形不做）**。逐条：
  - **estat szroeter**：`registry.yml:1055-1065`，`level: E1`, tol 1e-12。依据可读 `szroeter.ado:158-178`：`Q=(n²/(2(n-1)))·(h-mh)²/vh`，其中 `ht=rank(var)`，`mh/vh` 为秩均值与**样本**方差，`h` 为按残差平方加权的秩均值；chi2(df=1)。四种拒绝条件与 `szroeter.ado:13-22` 逐字一致；mtest() 四种校正依 `regress_postestimation.sthlp:537-540`。笔记：“E1 因为**没有与 Stata 运行对比**——没有捕获 fixture。”（`:1065`）。`NONEXACT_REPLICATION.md:75`。
  - **estat esize**：`registry.yml:1066-1078`，`level: E1`。依据 `regress_postestimation.sthlp:599-614`（eta² 等价于 R²；epsilon²/omega² 为调整 R²）及 Kerlinger (1964)、Grisson & Kim (2012)：`eta2=SS_effect/SS_total`、`epsilon2=(SS_effect-df_effect·MS_error)/SS_total`、`omega2=(SS_effect-df_effect·MS_error)/(SS_total+MS_error)`。eta² ≡ e(r2) 到 1e-12；非中心 F 区间（Smithson 2001）只断言结构属性。**E1(a)：无 Stata 数字存在**（`esize.ado` 把算术交给编译内置）（`:1078`）。`NONEXACT_REPLICATION.md:76`。
  - **estat auc**：`registry.yml:1091-1101`，`level: E1`。依据 `lroc.ado:47-49`（ROC 曲线梯形面积，与 Mann-Whitney U/(n1·n0) 代数恒等）；不变量：对 predictor 取负与仿射变换不变、噪声更大面积更小。笔记：“未与 Stata 运行对比……翻转 y 的旧测试失败，因为模型会**重拟合**、系数变号、排序不变、AUC 不变（实测系数 −2.4234）。**E1(a)：无 Stata 数字存在——没有为 r(area) 捕获 fixture。**”（`:1101`）。`NONEXACT_REPLICATION.md:78`。
  - **estat mundlak**：`registry.yml:1115-1125`，`level: E1`。依据 `xtreg_postestimation.sthlp:366-370`（加入回归量的组内均值并联合检验为零，检验 nu 与 x 不相关）；不变量测试 1e-10 重建联合 Wald，相关数据 p<0.001 拒绝、不相关数据 0.05 不拒绝。笔记：“无 Stata fixture……两个 API 事实：`model_name` 是 Stata 的拼写（'xtreg, re'），`panel_entity` 存的是**编码组标签**而非列名，所以 entity=/time= 必须显式传。**E1(a)：Mundlak 检验无 Stata fixture。**”（`:1125`）。`NONEXACT_REPLICATION.md:80`。

### bootstrap / exp_list、jackknife、synth / synth2

- **本项无实时捕获输出（无 Stata 数值参照/图形不做）** —— `evidence/stata_complete_output.txt` 的 26 节里没有 `bootstrap`/`exp_list`/`jackknife`/`synth`/`synth2` 的 Stata 脚本/输出节（qreg/sqreg/bsqreg 节的 bootstrap 输出属于分位数回归，不是这些命令）。只给 registry 笔记：
  - **bootstrap**：`registry.yml:791-803`，`level: E2`, tol 1e-7；seed 20261023、reps 200、r(mean)：Stata `_bs_1 b=1.838714755904454, se=0.07917283273150272`，westata b gap 0、se gap 1.1e-9（rel 1.4e-8）；`[R] set seed` 参考值已复现。笔记（`:802`）：实现 MT19937-64 后两处关键步骤 —— `runiform()` 与重采样索引 400/400 精确仍差 1.5%，因 `bsampl_w` 返回**权重**而非行样本，用第二条 uniform 流打破并列；复现后 b gap 0、se gap 1.4e-8。`retest_gap` E3→E2（worst tier B，5 行）。
  - **bootstrap/permute exp_list**：`registry.yml:817-829`，`level: E2`, tol 1e-2；`bootstrap (m: value=r(mean)), reps(2000) seed(20261023)`：Stata `_bs_1 1.838715, se .073721`，westata `1.838714755904454, se 0.0735211625879815`（2000 reps 差 0.27%）。`[U] exp_list` 是小封闭文法（`exp_list → (name: elist)`；`specname → _b|_b[]|_se|_se[]|r(stat)|e(stat)`），递归下降解析已实现；两个刻意拒绝：裸 `_b`、`[eqno]_b[x]`（`:828`）。`retest_gap` E3→E2（tier B，2 行）。
  - **jackknife**：`registry.yml:777-790`，`level: E2`, tol 1e-6；mean y（400 obs）Stata `b=0.7552785610919946, V=0.015102300026884398`，westata b gap 0、V gap 3.7e-9；regress y x1 x2 系数 gap 8.9e-16、V gap 7.4e-6。笔记（`:788`）：与 Stata 差 7.4e-6 已理解为 Stata 用 Sherman–Morrison 更新（单一最佳缩放 0.9974973603895577 复现到 7.7e-9，而 (n−1)/n=0.9975）；保留直接重估以免用不可验证的更新公式换第六位。**注意此归因后来被推翻**：`retest/REPORT.md:240-243` 用 `Fraction` 精确有理数证明 westata 差 6.4e-15、**Stata 偏 5.11e-7**，真因是 Stata 单精度存储 —— **westata 更准，不是缺陷**。引用时用后一结论。`retest_gap` E3→E2（tier C，4 行）。
  - **synth**：`registry.yml:1153-1164`，`level: E2`, tol 1e-1；8 个可比情形实测边界（2026-11-11 自适应内点 QP 细化后）：`|dV|≤1.4e-13`（机器精度，8/8）；`|dW|=0`（6/8，两个近秩 1 池 ≤9e-3）；`|dX_balance|=0`（6/8，最差 9.3e-2）；`|dY_synthetic|=0/3e-14`（6/8，最差 2.9e-1）；`|dRMSPE|≤3.6e-4`（良态），最差 6.9e-2。根因：Vmax>0.98 时 H 近秩 1，Stata 的 Vanderbei/LOQO 插件返回早停稠密迭代，westata 用对偶间隔停止的自适应内点法复现其轨迹。`nested allopt` 的 W 精确、RMSPE 3.5e-9；plain nested 损失更低（6.2580 vs 6.5268）。**E3 作为整命令声明被排除**（QP 最优面非唯一、插件停在非最优面）。图形未做（`README.md:386-389`、`NONEXACT_REPLICATION.md:150`）。
  - **synth2**：`registry.yml:1166-1177`，`level: E2`, tol 3.0e1；5 个全精度捕获（smoking.dta, California/ADH2010）。`e(N/T/T0/T1/K/J)` 精确；`e(bal)≤6.6e-14`、`e(U_wt)` 精确、`e(V_wt)≤1.2e-14`；`e(rmse)≤2.7e-5`、`e(r2)≤1.4e-8`、`e(att)≤2.7e-7`；`e(pval)≤3.8e-6`（cut(2) 时 ≤1.8e-2）；`e(mspe)` 每行最大 |d| 中位 1.5e-3、80% ≤1e-2、39 个退化伪单位中 2 个最大 2.1e1。根因：包装器，全部优化委托 `ws.synth`，继承其 E2 RMSPE；退化单位 QP 秩亏。**图形选项（figure/nofigure/savegraph/show/graphlist）与 Stata frame()/symbol() 刻意拒绝/省略**（`:1177`、`README.md:387`、`NONEXACT_REPLICATION.md:150`）。

---

## 5. 汇总：本范围内“可引用 / 不可引用”速查

| 命令 | 当前等级 | 可引用部分 | 不可引用/需注意 |
|---|---|---|---|
| `ivregress 2sls/liml/gmm`（含 robust/cluster） | E3（`registry.yml:72,908,918`） | 系数、SE、VCE(HC0/CR0)机器精度 | `e(df_r)=N` vs Stata `.`（刻意，`FIX_REPORT.md:120`）；历史 2.9e-2/CR1 已过期 |
| `margins` | E3（修复后 `FIX_REPORT.md:55`） | AME、SE、z、CI | 旧固定步长 SE 差 5.4e-2 已修 |
| `nlcom` | E2（`registry.yml:172`） | 点估计、SE；z/正态区间约定已对齐 | Stata 自身 delta CI 有 ~2e-6 偏移（`REPORT.md:339`） |
| `test` / `lincom` | E3（`registry.yml:118,129`） | 统计量、df、p（1e-12） | — |
| `lrtest` | E3（`registry.yml:197`） | LR chi2、df、p | df=0 已改 r(498)（`FIX_REPORT.md:59`）；非嵌套负 LR 已对齐 |
| `hausman` | E3（`registry.yml:207`） | chi2（含非正定负值）、df、p | 历史 clamp 已修（`modeltests.py:917-930`）；文档快照仍滞后 |
| `testnl` | — | — | 接受 Stata r(198) 的超集语法（`REPORT.md:263`） |
| `teffects nnmatch` | E1(b)（`registry.yml:662`） | 点估计精确 3.6e-15 | SE 5–7% 差距；`biasadj()` 不支持 |
| `teffects psmatch, atet` | **E3（0.6.14 已解决）**（`options.md:189-243`） | 两分支方差逐位精确、`variance_matches_stata=True` | README:373 的 2.8e-2 是过期快照 |
| `estat granger` | E2 不可归因 | 回归 ATET、自由度 | 统计量最差 5.5e-1（`README.md:372`） |
| `permute` | E1(a)（`registry.yml:805`） | 显著性结论（分布等价） | 同 seed 不逐值复现（p 差 1.21e-2） |
| `bootstrap` / `exp_list` | E2（`registry.yml:792,818`） | b/SE（1e-8 级）、封闭文法表达式 | reps 有限时 SE 有 0.27% 差 |
| `jackknife` | E2 标签（`registry.yml:778`） | 系数 1e-16；**SE 比 Stata 更准** | 标签例外，勿当作 westata 缺陷（`REPORT.md:240-243`） |
| `synth` / `synth2` | E2（`registry.yml:1154,1167`） | V/W/balance/rmse/r2/att 给定边界内 | 退化 QP 最差项；整命令非 E3；**图形不做** |
| `estat weakrobust/moran/szroeter/esize/auc/mundlak` | E1（`registry.yml:1055-1125`） | 内部不变量/结构性质 | 无 Stata 数值参照；CLR 拒绝、moran 可能不同、图形/无 fixture |

**总原则**：区分“过期快照”（GMM 2.9e-2、IV CR1、margins 5.4e-2、hausman clamp、lrtest df=0、psmatch 2.8e-2、jackknife 归因）——这些都已被修复或推翻，引用会误导；与“当前真实差距”（nnmatch SE、estat granger 统计量、permute p、synth/synth2 边界、E1 无参照项）——这些必须标注不可精确引用。
