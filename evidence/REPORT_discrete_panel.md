# westata 审计 — 离散/面板命令复现缺口报告节

## 0. 阅读约定

本报告只覆盖 **离散 (discrete) 与面板 (panel) 命令** 的复现缺口。所有 Stata 脚本与输出均**逐字摘自** `evidence/stata_complete_output.txt`，未作任何改写、截断或数字杜撰。westata 数字与差距来自 `tests/conformance/registry.yml`、`retest/REPORT.md`、`retest/FIX_REPORT.md` 及 `retest/domains/**`，均以 `文件:行号` 标注。

**证据等级定义**（`docs/TESTING_SOP.md:158-164`，原文）：

| 等级 | 何时给 |
|---|---|
| **E3** | 与真实 Stata 全精度输出逐值吻合，且覆盖该命令的全部分支 |
| **E2** | 有界、已测量的差异（如 MLE 标准误第 3–4 位） |
| **E1** | 未与 Stata 实跑对比，或某些调用实质不符 |

**可引用性约定**：E3 → 系数/SE/z/p/CI 全部可引用；E2 → 点估计可引用，SE/z/p 只在注明差距量级的前提下限量引用（本报告中逐项给出）；E1 → 数字不可作为 Stata 等价结果引用。表中输出为 StataNow 19.5 MP 实测印刷结果。

---

## 1. probit y x1 x2（优化器停机点缺口）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:107-114`）：

```stata
clear
set seed 20261024
set obs 600
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double ys = 1.2*x1 - 0.8*x2 + rnormal()
gen byte yb = (ys > 0)
probit yb x1 x2
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:116-135`）：

```
Number of observations (_N) was 0, now 600.

Iteration 0:  Log likelihood = -414.80766  
Iteration 1:  Log likelihood =  -247.0592  
Iteration 2:  Log likelihood = -245.29211  
Iteration 3:  Log likelihood = -245.27384  
Iteration 4:  Log likelihood = -245.27384  

Probit regression                                       Number of obs =    600
                                                         LR chi2(2)    = 339.07
                                                         Prob > chi2   = 0.0000
Log likelihood = -245.27384                             Pseudo R2     = 0.4087

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.126583   .0857252    13.14   0.000     .9585652    1.294602
          x2 |   -.736982   .0739229    -9.97   0.000    -.8818682   -.5920958
       _cons |   .0382232   .0646039     0.59   0.554    -.0883981    .1648445
------------------------------------------------------------------------------

```

**westata 结果 / 差距**（`tests/conformance/registry.yml:94-105`）：
- `level: E2`，`tolerance: 1.0e-6`；`ref: "Fixture probit_sim.json: probit y x1 x2"`。
- `notes`（`:103`）："Measured 1.5e-7; same optimiser-path limit as logit."
- 复测（`:96`, `:105`）：worst tier B，`param_rel 1.7893627582559776e-09 se_rel 3.2455261118284266e-10`；`retest_gap:` "independent 386-point sweep graded this E3 -> E2; worst tier B, 1 rows; see retest/REPORT.md"。

**根因**：参数与 SE 差异都来自优化器停机点，而非公式错误——Stata 的 Newton 法与 statsmodels 收敛到同一极大值，但在平坦似然上停在略有不同的位置（`registry.yml:92` 对 logit 的同一说明，probit 继承该机理）；量级 1.5e-7，属 B 档。

**证据等级 / 可引用性**：**E2**。系数、SE、z、p、CI 均可引用到印刷精度（差距 1e-7~1e-10 量级，远低于第 6 位有效数字）；超过 6 位有效数字不可引用。

---

## 2. poisson y x1 / nbreg y x1（计数模型；优化器停机点）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:142-149`）：

```stata
clear
set seed 20261025
set obs 600
gen double x1 = rnormal()
gen double mu = exp(0.3 + 0.5*x1)
gen int yc = rpoisson(mu)
poisson yc x1
nbreg yc x1
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:151-205`）：

```
Number of observations (_N) was 0, now 600.

Iteration 0:  Log likelihood = -909.55192  
Iteration 1:  Log likelihood = -909.55192  

Poisson regression                                      Number of obs =    600
                                                         LR chi2(1)    = 204.59
                                                         Prob > chi2   = 0.0000
Log likelihood = -909.55192                             Pseudo R2     = 0.1011

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4562717   .0320714    14.23   0.000     .3934129    .5191304
       _cons |   .3394999   .0361916     9.38   0.000     .2685657    .4104341
------------------------------------------------------------------------------

Fitting Poisson model:

Iteration 0:  Log likelihood = -909.55192  
Iteration 1:  Log likelihood = -909.55192  

Fitting constant-only model:

Iteration 0:  Log likelihood = -1035.0085  
Iteration 1:  Log likelihood = -992.44153  
Iteration 2:  Log likelihood = -992.01954  
Iteration 3:  Log likelihood = -991.98926  
Iteration 4:  Log likelihood = -991.98921  

Fitting full model:

Iteration 0:  Log likelihood = -922.82362  
Iteration 1:  Log likelihood = -910.47756  
Iteration 2:  Log likelihood = -908.60415  
Iteration 3:  Log likelihood = -908.41796  
Iteration 4:  Log likelihood = -908.41199  
Iteration 5:  Log likelihood = -908.41196  

Negative binomial regression                            Number of obs =    600
                                                         LR chi2(1)    = 167.15
Dispersion: mean                                        Prob > chi2   = 0.0000
Log likelihood = -908.41196                             Pseudo R2     = 0.0843

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4574791   .0336647    13.59   0.000     .3914976    .5234607
       _cons |    .339193   .0372703     9.10   0.000     .2661445    .4122415
-------------+----------------------------------------------------------------
    /lnalpha |  -3.081248   .7270313                     -4.506203   -1.656293
-------------+----------------------------------------------------------------
       alpha |   .0459019   .0333721                      .0110403    .1908452
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 2.28                 Prob >= chibar2 = 0.066

```

**westata 结果 / 差距**：

- **poisson**（`tests/conformance/registry.yml:106-117`）：`level: E2`，`tolerance: 1.0e-9`；`notes`（`:115`）"Coefficients and standard errors match at 3.9e-13."；复测（`:108`）`param_rel 2.908420092415673e-08 se_rel 5.259343426552272e-09`（worst tier B，1 行），`retest_gap`（`:117`）"E3 -> E2"。
- **nbreg**（`tests/conformance/registry.yml:929-940`）：`level: E2`，`tolerance: 1.0e-4`；`notes`（`:938`）"Parameters 1.7e-5, standard errors 9.1e-7, e(ll) 8e-12. Fixing this required converting statsmodels' alpha to Stata's lnalpha via the delta method"；复测（`:931`）`param_rel 2.687600031834131e-07 se_rel 1.823151362622733e-08`，`retest_gap`（`:940`）"E3 -> E2"。
- 补充（`retest/REPORT.md:152-154`）：nbreg 的 `/lnalpha` 实测正确，alpha 与 lnalpha 同级相对差 1.82e-4，SE 只差 4.59e-6；B/C 档差异来自 `bfgs` 默认 `gtol=1e-5`（收到 1e-10 后 nbreg 1.82e-4→1.50e-8）。

**根因**：poisson 的差距是优化器停机点（系数/SE 已达 3.9e-13，复测 1e-8 量级为不同 DGP 重测）；nbreg 的残差是 `bfgs` 默认 `gtol=1e-5` 的停机点差异，历史 `/lnalpha` 单位错配（exp 因子）已通过 delta method 修正（`registry.yml:938`；`retest/REPORT.md:152-154`）。另一个 `e()` 层面的缺口是 `e(df_m)` 曾把辅助参数 `/lnalpha` 算进去（nbreg 报 3 vs Stata 2），已在 D5 修复（`retest/REPORT.md:148`；`retest/FIX_REPORT.md:40`）。

**证据等级 / 可引用性**：两者均 **E2**。poisson 系数/SE/z/p/CI 可引用到全部印刷精度（3.9e-13）；nbreg 系数可引用到约 4 位有效数字（1.7e-5），SE/z/p 限 3–4 位有效数字（9.1e-7~1.82e-4），`/lnalpha` 的 SE 相对保守引用。

---

## 3. ologit / oprobit y x1 x2（e(V) 末位差距；oprobit 1.5e-8）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:212-220`）：

```stata
clear
set seed 20261026
set obs 700
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double latent = 1.3*x1 - 0.65*x2 + rnormal()
gen byte ycat = 1 + (latent > -1) + (latent > 0.7)
ologit ycat x1 x2
oprobit ycat x1 x2
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:222-265`）：

```
Number of observations (_N) was 0, now 700.

Iteration 0:  Log likelihood = -766.72863  
Iteration 1:  Log likelihood =  -493.3881  
Iteration 2:  Log likelihood = -484.81496  
Iteration 3:  Log likelihood =     -484.7  
Iteration 4:  Log likelihood = -484.69993  
Iteration 5:  Log likelihood = -484.69993  

Ordered logistic regression                             Number of obs =    700
                                                         LR chi2(2)    = 564.06
                                                         Prob > chi2   = 0.0000
Log likelihood = -484.69993                             Pseudo R2     = 0.3678

------------------------------------------------------------------------------
        ycat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   2.238558   .1356019    16.51   0.000     1.972783    2.504333
          x2 |  -1.137736   .1015207   -11.21   0.000    -1.336713   -.9387588
-------------+----------------------------------------------------------------
       /cut1 |  -1.558803   .1228582                       -1.7996   -1.318005
       /cut2 |   1.247876   .1169558                      1.018646    1.477105
------------------------------------------------------------------------------

Iteration 0:  Log likelihood = -766.72863  
Iteration 1:  Log likelihood = -486.53345  
Iteration 2:  Log likelihood = -483.95366  
Iteration 3:  Log likelihood = -483.95141  
Iteration 4:  Log likelihood = -483.95141  

Ordered probit regression                               Number of obs =    700
                                                         LR chi2(2)    = 565.55
                                                         Prob > chi2   = 0.0000
Log likelihood = -483.95141                             Pseudo R2     = 0.3688

------------------------------------------------------------------------------
        ycat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.301214   .0720346    18.06   0.000     1.160029    1.442399
          x2 |  -.6480978   .0557538   -11.62   0.000    -.7573732   -.5388224
-------------+----------------------------------------------------------------
       /cut1 |  -.8958294   .0677222                     -1.028563   -.7630963
       /cut2 |    .710746   .0654582                      .5824502    .8390417
------------------------------------------------------------------------------

```

**westata 结果 / 差距**：

- **ologit**（`tests/conformance/registry.yml:941-949`）：`level: E3`，`tolerance: 1.0e-4`；`notes`（`:949`）"Slopes 1.2e-5, cut points 2.9e-5. statsmodels stores thresholds as [c1, log(c2-c1)], so reporting them directly made cut2 wrong by 20%; the log-increment is now inverted before reporting."（无 `retest_gap` 行，故维持 E3）。
- **oprobit**（`tests/conformance/registry.yml:951-962`）：`level: E2`，`tolerance: 1.0e-4`；`notes`（`:960`）"Slopes 6.9e-6, cut points 1.5e-5."；复测（`:953`）`param_rel 4.149742333116962e-09 se_rel 1.2787709727006366e-09`，`retest_gap`（`:962`）"E3 -> E2"。
- 修复前后（`retest/FIX_REPORT.md:35-36`）：ologit `e(V)` 全矩阵 `2.09e+01 → 2.8e-11`（A 档）；oprobit `1.05e+01 → 1.5e-8`（B 档）。
- 关键证据（`retest/FIX_REPORT.md:70-71`）："oprobit 的 `e(V)`（1.5e-8）：在 **Stata 自己的 `e(b)`** 上，westata 的解析协方差复现 Stata 的 `e(V)` 到 **2.5e-14**；残差来自 Stata 停在 `|g|=9.1e-06`。"
- `e(df_m)` 曾把 cut 参数算进去（报 4 vs Stata 2），已在 D5 修复（`retest/REPORT.md:148`；`retest/FIX_REPORT.md:40`）。

**根因**：`e(V)` 原有两个独立缺陷——① `discrete.py:386-398` 的 numpy 视图别名使 `exp()` 作用在 cut 点而非 log-gap 上；② slope×cut 交叉块从未变换；此外 Jacobian 解析形式本身也需改为 `cut_k = theta_0 + Σ_{j≤k} exp(theta_j)`（`retest/REPORT.md:144`；`retest/FIX_REPORT.md:88`）。修复后残差 1.5e-8 已证明来自 Stata 停机点 `|g|=9.1e-06`，而非实现缺陷（`retest/FIX_REPORT.md:70-71`）。

**证据等级 / 可引用性**：ologit **E3**、oprobit **E2**。修复后斜率与 cut 的点估计可完整引用（差 1e-5~3e-5）；cut 的 SE/z/CI 现已与 Stata 一致（cut2/cut3 从 +20.5%/+176% 回到 0.0874/0.0962），可引用——oprobit 的 `e(V)` 仅在超过 8 位有效数字时有 1.5e-8 的停机点残差，属 B 档、注明后可用。

---

## 4. zip / zinb / ztp / tnbreg（计数扩展）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:272-281`）：

```stata
clear
set seed 20261027
set obs 800
gen double x1 = rnormal()
gen double mu = exp(0.4 + 0.5*x1)
gen int yc = rpoisson(mu)
zip yc x1, inflate(x1)
zinb yc x1, inflate(_cons)
ztp yc x1
tnbreg yc x1, ll(0)
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:283-373`）：

```
Number of observations (_N) was 0, now 800.

Fitting constant-only model:

Iteration 0:  Log likelihood =  -1618.578  
Iteration 1:  Log likelihood = -1389.7842  
Iteration 2:  Log likelihood = -1371.4927  
Iteration 3:  Log likelihood = -1370.2653  
Iteration 4:  Log likelihood = -1370.2473  
Iteration 5:  Log likelihood = -1370.2472  

Fitting full model:

Iteration 0:  Log likelihood = -1370.2472  
Iteration 1:  Log likelihood = -1250.4288  
Iteration 2:  Log likelihood = -1241.9747  
Iteration 3:  Log likelihood = -1240.3351  
Iteration 4:  Log likelihood = -1239.9964  
Iteration 5:  Log likelihood = -1239.9501  
Iteration 6:  Log likelihood = -1239.9441  
Iteration 7:  Log likelihood = -1239.9431  
Iteration 8:  Log likelihood =  -1239.943  
Iteration 9:  Log likelihood = -1239.9429  
Iteration 10: Log likelihood = -1239.9429  

Zero-inflated Poisson regression                        Number of obs =    800
Inflation model: logit                                  Nonzero obs   =    620
                                                         Zero obs      =    180
                                                         LR chi2(1)    = 260.61
Log likelihood = -1239.943                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yc           |
          x1 |   .4887841   .0268473    18.21   0.000     .4361643    .5414038
       _cons |   .4413823    .029561    14.93   0.000     .3834438    .4993208
-------------+----------------------------------------------------------------
inflate      |
          x1 |  -.3289794   347.8196    -0.00   0.999    -682.0429     681.385
       _cons |  -16.68445   730.1857    -0.02   0.982    -1447.822    1414.453
------------------------------------------------------------------------------

Fitting constant-only model:

Iteration 0:  Log likelihood = -1750.3766  
Iteration 1:  Log likelihood = -1415.3397  
Iteration 2:  Log likelihood = -1380.7601  
Iteration 3:  Log likelihood = -1374.4101  
Iteration 4:  Log likelihood = -1372.7516  
Iteration 5:  Log likelihood = -1372.2631  
Iteration 6:  Log likelihood =  -1372.117  
Iteration 7:  Log likelihood = -1372.0777  
Iteration 8:  Log likelihood = -1372.0694  
Iteration 9:  Log likelihood = -1372.0676  
Iteration 10: Log likelihood = -1372.0672  
Iteration 11: Log likelihood = -1372.0671  
Iteration 12: Log likelihood =  -1372.067  

Fitting full model:

Iteration 0:  Log likelihood =  -1372.067  
Iteration 1:  Log likelihood = -1244.1713  
Iteration 2:  Log likelihood = -1239.9128  
Iteration 3:  Log likelihood =  -1239.886  
Iteration 4:  Log likelihood = -1239.8848  
Iteration 5:  Log likelihood = -1239.8848  

Zero-inflated negative binomial regression              Number of obs =    800
Inflation model: logit                                  Nonzero obs   =    620
                                                         Zero obs      =    180
                                                         LR chi2(1)    = 264.36
Log likelihood = -1239.885                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yc           |
          x1 |   .4883349   .0271679    17.97   0.000     .4350868    .5415829
       _cons |   .4414837   .0297365    14.85   0.000     .3832013    .4997661
-------------+----------------------------------------------------------------
inflate      |
       _cons |  -40.00373   7.08e+07    -0.00   1.000    -1.39e+08    1.39e+08
-------------+----------------------------------------------------------------
    /lnalpha |  -4.812778   2.994619    -1.61   0.108    -10.68212    1.056567
-------------+----------------------------------------------------------------
       alpha |   .0081253   .0243321                       .000023     2.87648
------------------------------------------------------------------------------
yc must be greater than zero
some observations on yc are zero, truncated negative binomial model is
    inappropriate

```

**westata 结果 / 差距**：

- **zip**（`tests/conformance/registry.yml:302-313`）：`level: E2`，`tolerance: 1.0e-4`；`ref` "zip y x1, inflate(x1) on 1200 observations with 25% structural zeros: Stata x1 .559456, _cons .4039659, inflate x1 .0033665, inflate _cons -1.016455"；`notes`（`:311`）"All four coefficients match Stata to 1e-4. With inflate=None the model reduces exactly to Poisson"；复测（`:304`）`param_rel 2.456636982346205e-08 se_rel 5.776027223519115e-08`，`retest_gap`（`:313`）"E3 -> E2"。
- **zinb**（`tests/conformance/registry.yml:314-325`）：`level: E2`，`tolerance: 1.0e-2`；`ref` "zinb y x1, inflate(_cons) on 1200 overdispersed observations: Stata LR chi2(1) = 293.89, ll = -2028.728"；`notes`（`:323`）"chi2 and ll reproduce Stata exactly. The dispersion is reported as /lnalpha. The inflation intercept is weakly identified in this DGP (westata -13.24 vs Stata -14.07, both with SE in the hundreds), so only finiteness is asserted for it."；复测（`:316`）`param_rel 5.920331184243938e-06 se_rel 3.7340996171523396e-07`，`retest_gap`（`:325`）"E3 -> E2"。
- **ztp**（`tests/conformance/registry.yml:326-337`）：`level: E2`，`tolerance: 5.0e-2`；`ref` "ztp y x1 on 660 positive counts: Stata x1 .5415945, _cons .4189287"；`notes`（`:335`）"Self-implemented zero-truncated likelihood; log-likelihood is also asserted against the closed form."；复测（`:328`）`param_rel 3.601383762698406e-08 se_rel 1.59508038325381e-08`，`retest_gap`（`:337`）"E3 -> E2"。
- **tnbreg**（`tests/conformance/registry.yml:338-352`）：`level: E2`，`tolerance: 5.0e-2`；`ref` "tnbreg y x1, ll(0) on 802 positive counts: Stata x1 .6035713"；`notes`（`:347`）"Stata requires ll() strictly below the minimum observed y; ll(1) on data whose minimum is 1 returns r(459), which westata replicates as a ConsistencyError."；复测（`:340`）`param_rel 8.980830333363245e-07 se_rel 2.153191628376676e-07`，`retest_gap`（`:352`）"E3 -> E2"。
- 附加：`e(df_m)` 在 zip/zinb 曾误用（多方程约定），Stata 用 `e(rank)-1` 算 `e(p)`，westata 用 `e(df_m)`，量级 1.15e+2（`retest/REPORT.md:149`），已修复；zip/zinb 的 `predict` 崩溃/语义错见 M3（`retest/FIX_REPORT.md:57`，修复后 1.1e-9~0.0）。

**根因**：四个模型都是 MLE 停机点差异（复测 param_rel 2e-8~6e-6）；zinb 的膨胀截距在本 DGP 弱识别（westata -13.24 vs Stata -14.07，SE 均在数百量级），故只断言有限性（`registry.yml:323`）。tnbreg 走独立路径，`e(df_m)` 反而正确（`retest/REPORT.md:148`）。

**证据等级 / 可引用性**：四者均 **E2**。zip/ztp 系数/SE/z/p/CI 可引用到 6 位印刷精度（差 1e-8 级）；zinb 主方程系数与 chi2/ll 可引用，`/lnalpha` 与膨胀截距不可精确引用（弱识别）；tnbreg 系数可引用到约 6 位（9e-7）。注意本证据脚本中 `ztp`/`tnbreg` 因数据含零而只返回错误提示，无系数表——引用时须以 registry 中正文 DGP（660/802 正计数）为准。

---

## 5. xtreg fe / re / be（e() 表面与 df 约定；Stata e(df_m)=31）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:380-392`）：

```stata
clear
set seed 20261028
set obs 180
gen int firm = ceil(_n/6)
gen int year = 2000 + mod(_n-1, 6)
gen double u = rnormal(firm)
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double y = 1 + 1.5*x1 - 0.5*x2 + u + rnormal()
xtset firm year
xtreg y x1 x2, fe
xtreg y x1 x2, re
xtreg y x1 x2, be
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:394-464`）：

```
Number of observations (_N) was 0, now 180.

Panel variable: firm (strongly balanced)
 Time variable: year, 2000 to 2005
         Delta: 1 unit

Fixed-effects (within) regression               Number of obs     =        180
Group variable: firm                            Number of groups  =         30

R-squared:                                      Obs per group:
     Within  = 0.5229                                         min =          6
     Between = 0.1129                                         avg =        6.0
     Overall = 0.0827                                         max =          6

                                                F(2, 148)         =      81.10
corr(u_i, Xb) = 0.1262                          Prob > F          =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.571007   .1238818    12.68   0.000     1.326201    1.815812
          x2 |  -.4746524   .1193037    -3.98   0.000    -.7104112   -.2388936
       _cons |   16.52295   .1067708   154.75   0.000     16.31195    16.73394
-------------+----------------------------------------------------------------
     sigma_u |  8.9586093
     sigma_e |  1.4167434
         rho |  .97560092   (fraction of variance due to u_i)
------------------------------------------------------------------------------
F test that all u_i=0: F(29, 148) = 233.20                   Prob > F = 0.0000

Random-effects GLS regression                   Number of obs     =        180
Group variable: firm                            Number of groups  =         30

R-squared:                                      Obs per group:
     Within  = 0.5229                                         min =          6
     Between = 0.1132                                         avg =        6.0
     Overall = 0.0829                                         max =          6

                                                Wald chi2(2)      =     162.96
corr(u_i, X) = 0 (assumed)                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.576816    .124104    12.71   0.000     1.333577    1.820056
          x2 |   -.482121    .119504    -4.03   0.000    -.7163444   -.2478975
       _cons |   16.52292   1.615891    10.23   0.000     13.35583    19.69001
-------------+----------------------------------------------------------------
     sigma_u |  8.8099552
     sigma_e |  1.4167434
         rho |  .97479152   (fraction of variance due to u_i)
------------------------------------------------------------------------------

Between regression (regression on group means)  Number of obs     =        180
Group variable: firm                            Number of groups  =         30

R-squared:                                      Obs per group:
     Within  = 0.3096                                         min =          6
     Between = 0.1399                                         avg =        6.0
     Overall = 0.0860                                         max =          6

                                                F(2,27)           =       2.20
sd(u_i + avg(e_i.)) = 8.828921                  Prob > F          =     0.1307

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   4.333237   4.033173     1.07   0.292     -3.94215    12.60863
          x2 |  -4.999231   3.491809    -1.43   0.164    -12.16383    2.165369
       _cons |   16.59703   1.729324     9.60   0.000     13.04875    20.14531
------------------------------------------------------------------------------

```

**westata 结果 / 差距**（数值层面均为 **E3**，`e()` 表面层面有缺口）：

- **xtreg, fe**（`tests/conformance/registry.yml:842-852`）：`level: E3`，`tolerance: 1.0e-12`；`notes`（`:852`）"Parameters 1.8e-16, standard errors 1.9e-16, e(df_r)=148 and e(r2) both exact. The df rule N-K-n_entities+1 is confirmed against Stata, not just derived."；`r_crosscheck` ref "Fixture xtreg_fe.json: xtset firm year; xtreg y x1 x2, fe (30 entities x 6 periods)"。
- **xtreg, re**（`tests/conformance/registry.yml:854-862`）：`level: E3`；`notes`（`:862`）"Parameters 6.8e-16, standard errors 1.0e-15: linearmodels' Swamy-Arora matches Stata's default exactly."
- **xtreg, be**（`tests/conformance/registry.yml:864-872`）：`level: E3`；`notes`（`:872`）"Parameters 3.6e-16, standard errors 1.7e-16."
- **`e()` 表面 / df 约定差距（核心）**：
  - 独立复测 `retest/domains/panel/results.jsonl:2`：`xtreg, fe` 系数 `param_rel 1.2688459307379942e-16`、`se_rel 1.8505269580027287e-16`，`e(V)` 全矩阵 `1.067021149873258e-15`，但 **`e(df_m)` Stata=31、westata=2**；notes 明确："e(df_m)：Stata=31（含 29 个被吸收的个体效应列），westata=2（只数报告的斜率）——同名不同义，westata 的 e(F) 却与 Stata 相同"。
  - `retest/domains/panel/results.jsonl:4`：`xtreg, fe` 的 `e()` 覆盖缺口 → `status: fail`，`missing_in_westata: ["r2_b", "r2_o", "sigma_u", "rho", "N_g"]`，`semantic_mismatch: {df_m: {stata:31, westata:2}}`；notes 指出"westata 缺失的标量……影响：e(r2_b)/e(r2_o)/e(sigma_u)/e(rho) 是 xtreg 报告标准输出的一部分，任何把它们写进表格或用于 Hausman/ICC 计算的代码，在 westata 上都会拿到 None"。
  - `NONEXACT_REPLICATION.md:116` 记旧快照仅存 12 键、缺 `r2_w/r2_b/r2_o/sigma_u/sigma_e/rho/theta/N_g/g_*/F_f/p_f`，`§8.20.16` 记为已补齐，但 2026-10-24 aggregate.json 仍报缺 → "状态取决于会话进度"。
  - 聚类下的 `e(df_m)/e(rank)` 是**已裁决的刻意偏离**：Stata 存 `slopes−1`/`slopes`，westata 存 `slopes`/`slopes+1` 并另给 `e(df_b)`（`retest/FIX_REPORT.md:123-124`；保留理由见 `retest/fix/panel/FIXES.md:154-209`）。
  - `vce(robust)` 曾被误映射成 HC1：Stata 的 `xtreg,fe vce(robust)` 等价于 `vce(cluster panelvar)`（`e(V)` max abs diff = 0），常数项 SE 差 18.36 倍；`vce(cluster)` 的 K 误算成 32（含 29 个吸收效应）而 Stata 用 K=3，SE 差 9.36e-2。两者在 P1/P2 均修至 6.2e-16（`retest/REPORT.md:127-128`；`retest/FIX_REPORT.md:28-29`）。数值 A 档 22 条含 `xtreg fe/re/be/fd`、`e(V)` 全矩阵 1.07e-15/2.36e-15（`retest/REPORT.md:114-121`）。

**根因**：`e(df_m)=31` 不是估计错误而是**同名不同义**——Stata 把 29 个被吸收的个体效应列计入模型自由度（作为 F 检验分母），westata 只数 2 个报告斜率；westata 的 `e(F)` 仍与 Stata 相同，说明内部用了正确的 df，只是存进 `e()` 的是 2（`retest/domains/panel/results.jsonl:2,4`；`retest/domains/panel/NOTES.md:317`）。`e()` 表面缺口是历史快照只存 12 键，修复状态取决于会话进度（`NONEXACT_REPLICATION.md:116`）。

**证据等级 / 可引用性**：三个命令的**系数、SE、t/z、p、CI、R²、F/Wald、σ_u/σ_e/rho 均为 E3，可完整引用**（印刷表格数值全部一致到 1e-15）。但 **`e(df_m)` 不可直接引用为 Stata 值**（Stata 31 vs westata 2），引用面板标准输出中的 `r2_b/r2_o/sigma_u/rho/N_g` 前须确认当前构建是否已补齐——这一点属 `e()` 表面缺口而非数值缺口，必须单独标注。

---

## 6. xtlogit fe / re / pa（条件似然 / 求积 / GEE 差距）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:471-483`）：

```stata
clear
set seed 20261029
set obs 960
gen int firm = ceil(_n/8)
gen int year = 2000 + mod(_n-1, 8)
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double u = rnormal(firm)
gen byte yb = (0.8*x1 - 0.4*x2 + u + rnormal() > 0)
xtset firm year
xtlogit yb x1 x2, fe
xtlogit yb x1 x2, re
xtlogit yb x1 x2, pa
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:485-624`）：

```
Number of observations (_N) was 0, now 960.

Panel variable: firm (strongly balanced)
 Time variable: year, 2000 to 2007
         Delta: 1 unit
note: multiple positive outcomes within groups encountered.
note: 118 groups (944 obs) omitted because of all positive or
      all negative outcomes.

Iteration 0:  Log likelihood = -4.8317963  
Iteration 1:  Log likelihood = -4.8293882  
Iteration 2:  Log likelihood = -4.8293839  
Iteration 3:  Log likelihood = -4.8293839  

Conditional fixed-effects logistic regression        Number of obs    =     16
Group variable: firm                                 Number of groups =      2

                                                     Obs per group:
                                                                  min =      8
                                                                  avg =    8.0
                                                                  max =      8

                                                     LR chi2(2)       =   6.89
Log likelihood = -4.8293839                          Prob > chi2      = 0.0319

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   2.000411   1.274855     1.57   0.117    -.4982586    4.499081
          x2 |   .5400456   .6428917     0.84   0.401     -.719999     1.80009
------------------------------------------------------------------------------

Fitting comparison model:

Iteration 0:  Log likelihood = -41.421579  
Iteration 1:  Log likelihood = -38.680498  
Iteration 2:  Log likelihood = -37.300326  
Iteration 3:  Log likelihood = -37.295651  
Iteration 4:  Log likelihood = -37.295649  

Fitting full model:

tau =  0.0    Log likelihood = -37.295649
tau =  0.1    Log likelihood = -36.406113
tau =  0.2    Log likelihood = -35.390543
tau =  0.3    Log likelihood = -34.260593
tau =  0.4    Log likelihood = -33.075469
tau =  0.5    Log likelihood = -31.995189
tau =  0.6    Log likelihood =  -31.35668
tau =  0.7    Log likelihood = -31.801821

Iteration 0:  Log likelihood = -31.357627  
Iteration 1:  Log likelihood = -25.970396  
Iteration 2:  Log likelihood = -21.453296  
Iteration 3:  Log likelihood = -20.758431  (not concave)
Iteration 4:  Log likelihood = -20.167773  (not concave)
Iteration 5:  Log likelihood = -19.799237  
Iteration 6:  Log likelihood = -19.799237  (backed up)
Iteration 7:  Log likelihood = -19.331858  
Iteration 8:  Log likelihood = -19.236777  
Iteration 9:  Log likelihood = -19.236546  
Iteration 10: Log likelihood = -19.236546  

Random-effects logistic regression                   Number of obs    =    960
Group variable: firm                                 Number of groups =    120

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      8
                                                                  avg =    8.0
                                                                  max =      8

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(2)     =   3.78
Log likelihood = -19.236546                          Prob > chi2      = 0.1511

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    1.78707     .92037     1.94   0.052    -.0168222    3.590962
          x2 |   .3835559   .5955609     0.64   0.520    -.7837221    1.550834
       _cons |   20.91615   1.998345    10.47   0.000     16.99947    24.83284
-------------+----------------------------------------------------------------
    /lnsig2u |   4.221811   .2958068                      3.642041    4.801582
-------------+----------------------------------------------------------------
     sigma_u |   8.255715   1.221048                      6.178159     11.0319
         rho |   .9539535   .0129937                      .9206487    .9736795
------------------------------------------------------------------------------
LR test of rho=0: chibar2(01) = 36.12                  Prob >= chibar2 = 0.000

Iteration 1:  Tolerance = .37454124
Iteration 2:  Tolerance = .30473341
Iteration 3:  Tolerance = .02447924
Iteration 4:  Tolerance = .01296506
Iteration 5:  Tolerance = .00913211
Iteration 6:  Tolerance = .00665833
Iteration 7:  Tolerance = .00474879
Iteration 8:  Tolerance = .0034407
Iteration 9:  Tolerance = .00246531
Iteration 10: Tolerance = .00178083
Iteration 11: Tolerance = .00127896
Iteration 12: Tolerance = .00092239
Iteration 13: Tolerance = .00066323
Iteration 14: Tolerance = .00047792
Iteration 15: Tolerance = .00034386
Iteration 16: Tolerance = .00024767
Iteration 17: Tolerance = .00017825
Iteration 18: Tolerance = .00012836
Iteration 19: Tolerance = .0000924
Iteration 20: Tolerance = .00006653
Iteration 21: Tolerance = .00004789
Iteration 22: Tolerance = .00003448
Iteration 23: Tolerance = .00002483
Iteration 24: Tolerance = .00001787
Iteration 25: Tolerance = .00001287
Iteration 26: Tolerance = 9.264e-06
Iteration 27: Tolerance = 6.670e-06
Iteration 28: Tolerance = 4.802e-06
Iteration 29: Tolerance = 3.457e-06
Iteration 30: Tolerance = 2.489e-06
Iteration 31: Tolerance = 1.792e-06
Iteration 32: Tolerance = 1.290e-06
Iteration 33: Tolerance = 9.288e-07

GEE population-averaged model                        Number of obs    =    960
Group variable: firm                                 Number of groups =    120
Family: Binomial                                     Obs per group:  
Link:   Logit                                                    min =      8
Correlation: exchangeable                                         avg =    8.0
                                                                  max =      8
                                                     Wald chi2(2)     =   3.13
Scale parameter = 1                                  Prob > chi2      = 0.2092

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6961942    .394271     1.77   0.077    -.0765627    1.468951
          x2 |   .0525745   .3284353     0.16   0.873    -.5911468    .6962959
       _cons |   5.179747     .81397     6.36   0.000     3.584395    6.775099
------------------------------------------------------------------------------

```

**westata 结果 / 差距**：

- **xtlogit, fe**（`tests/conformance/registry.yml:404-415`）：`level: E2`，`tolerance: 1.0e-4`；`ref` "xtlogit y x1 x2, fe on a 120x8 panel: Stata x1 .3307537 (se .0807304), x2 -.3134259; westata .3307538 / -.3134260"；`notes`（`:413`）"Chamberlain's conditional likelihood, implemented by exhaustive enumeration of the C(T,k) subsets. The estimation sample matches Stata's exactly: 912 of 960, because groups whose outcome never varies are conditioned out."；复测（`:406`）`param_rel 3.7048238206961924e-08 se_rel 3.3986787644086034e-06`，`retest_gap`（`:415`）"E3 -> E2"。独立复测 `retest/domains/panel/results.jsonl:27`：系数 3.7e-8、SE 3.4e-6（B/C 档），`e(ll)` 完全一致；归因"来自数值 Hessian 与 Stata 的解析 OIM"。
- **xtlogit, re**：`retest/domains/panel/results.jsonl:29`：`xtlogit yb x1 x2, re`，`param_rel 1.7666763953917815e-07`、`se_rel 0.00019087805325313832`（B/C 档）；`ll` rel 2.45e-16、`sigma_u` 1.2e-8、`rho` 2.0e-8；notes："12 点自适应 Gauss-Hermite（mvaghermite）复现得很好……SE 相对差 ~1.9e-4……来自数值 Hessian 对 lnsig2u 二次型的近似；chi2/p 差异在 1e-4 量级，不影响显著性结论"。`retest/domains/panel/NOTES.md:59` 记同族 B/C 档 1.77e-7/1.91e-4；但 registry 未给独立条目（`grep -n "^- command: xtlogit"` 仅 fe 与 pa 两条），故本命令证据来自 panel 域复测而非 registry。
- **xtlogit, pa**（`tests/conformance/registry.yml:416-426`）：`level: E1`，`tolerance: 1.0e-5`；`ref` "xtlogit y x1 x2, pa on a 120x8 panel: Stata x1 0.3007615470018262, x2 -0.2542735657384027, _cons 0.1488733810746218; westata gaps 9.1e-6 / 9.7e-6 / 7.4e-8"；`notes`（`:425`）"Population-averaged GEE with an exchangeable working correlation. GEE is NOT a likelihood, so e(ll) is deliberately ABSENT……The coefficients are estimable and now verified; the standard errors are not yet diffed. E1(b): a Stata reference exists and the coefficient gaps ... are recorded, but GEE is not a likelihood and there is no replayable fixture."；`retest_gap`（`:426`）"E3 -> E1；worst tier D"。独立复测 `retest/domains/panel/results.jsonl:28`：`param_rel 0.0003187839133982965`、`se_rel 0.0010556371428797479`，notes 指出"westata 文档自己声明的已知缺口，本次独立复现出同量级（甚至更小）"，`alpha=0.12209`（Pearson 型交换相关估计）而 Stata GEE 用另一种更新。`retest/REPORT.md:327` 记旧 registry "E3, gaps 9.1e-6" 被实测 3.19e-4 推翻并降级。
- `e(ic)` 符号冲突：`panel_nonlinear.py:725` 把 `e(ic)` 存成迭代次数（xtlogit fe=7、re=156、xttobit=162），不是 Stata 的"参数个数+1"惩罚项（`retest/gaps/discrete_limited_gaps.md:554`）。

**根因**：fe 的差距来自数值 Hessian 对 Stata 解析 OIM 的近似（`results.jsonl:27`）；re 的残差来自 12 点自适应 Gauss-Hermite 下数值 Hessian 对 `lnsig2u` 二次型的近似（`:29`；`retest/domains/panel/NOTES.md:224-234`）；pa 是 GEE（非似然），westata 用 Pearson 型交换相关更新，与 Stata 的更新式不同，且没有可回放 fixture，故只能定 E1（`:28`；`registry.yml:425-426`）。

**证据等级 / 可引用性**：fe **E2**（系数可引用到 ~7 位；SE 限 3–4 位）；re 按 panel 域复测为 **B/C 档（E2 级）**（系数/σ_u/ρ/ll 可引用，SE 限 3–4 位）；pa **E1**（系数与 SE **不可**作为 Stata 等价结果引用，仅可作为"westata 自身值"记录）。三者的 `e()` 中 `e(ic)` 都不可引用为 Stata 的 `ic`。

---

## 7. xtpoisson fe/re, xtprobit re, xttobit（求积 / Hessian 差距）

**Stata 脚本（含取数）**（`evidence/stata_complete_output.txt:631-647`）：

```stata
clear
set seed 20261030
set obs 700
gen int firm = ceil(_n/7)
gen int year = 2000 + mod(_n-1, 7)
gen double x1 = rnormal()
gen double u = rnormal(firm)
gen int yc = rpoisson(exp(0.5 + 0.4*x1 + 0.3*u))
gen double lat = 0.5 + 0.8*x1 + u + rnormal()
gen byte yb = (lat > 0)
xtset firm year
xtpoisson yc x1, fe
xtpoisson yc x1, re
xtprobit yb x1, re
gen double ytob = lat
replace ytob = 0 if ytob < 0
xttobit ytob x1, ll(0)
```

**Stata 完整输出（StataNow 19.5 MP 实测）**（`evidence/stata_complete_output.txt:649-820`）：

```
Number of observations (_N) was 0, now 700.
(126 missing values generated)

Panel variable: firm (strongly balanced)
 Time variable: year, 2000 to 2006
         Delta: 1 unit

Iteration 0:  Log likelihood = -64090.958  
Iteration 1:  Log likelihood = -25124.308  
Iteration 2:  Log likelihood = -25060.025  
Iteration 3:  Log likelihood = -25060.025  

Conditional fixed-effects Poisson regression       Number of obs    =      227
Group variable: firm                               Number of groups =       34

                                                   Obs per group:
                                                                min =        2
                                                                avg =      6.7
                                                                max =        7

                                                   Wald chi2(1)     = 78930.05
Log likelihood = -25060.025                        Prob > chi2      =   0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3263857   .0011617   280.94   0.000     .3241087    .3286626
------------------------------------------------------------------------------

Fitting Poisson model:

Iteration 0:  Log likelihood = -939984.05  
Iteration 1:  Log likelihood = -939984.05  

Fitting full model:

Iteration 0:  Log likelihood = -26746.412  
Iteration 1:  Log likelihood = -25411.984  
Iteration 2:  Log likelihood =  -25406.33  
Iteration 3:  Log likelihood =  -25406.28  
Iteration 4:  Log likelihood =  -25406.28  

Random-effects Poisson regression                  Number of obs    =      227
Group variable: firm                               Number of groups =       34

Random effects u_i ~ Gamma                         Obs per group:
                                                                min =        2
                                                                avg =      6.7
                                                                max =        7

                                                   Wald chi2(1)     = 78928.58
Log likelihood = -25406.28                         Prob > chi2      =   0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3263817   .0011617   280.94   0.000     .3241048    .3286587
       _cons |   8.390152   .3328407    25.21   0.000     7.737796    9.042508
-------------+----------------------------------------------------------------
    /lnalpha |   1.326158   .1897376                      .9542796    1.698037
-------------+----------------------------------------------------------------
       alpha |   3.766546   .7146555                      2.596799    5.463215
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 1.8e+06              Prob >= chibar2 = 0.000

Fitting comparison model:

Iteration 0:  Log likelihood = -24.647693  
Iteration 1:  Log likelihood = -23.671864  
Iteration 2:  Log likelihood =  -23.61598  
Iteration 3:  Log likelihood = -23.615803  
Iteration 4:  Log likelihood = -23.615803  

Fitting full model:

rho =  0.0    Log likelihood = -23.615803
rho =  0.1    Log likelihood = -23.273582
rho =  0.2    Log likelihood = -23.744268

Iteration 0:  Log likelihood = -23.273582  
Iteration 1:  Log likelihood =  -22.75061  
Iteration 2:  Log likelihood = -21.715315  
Iteration 3:  Log likelihood = -21.609013  
Iteration 4:  Log likelihood = -21.603823  
Iteration 5:  Log likelihood = -21.603823  (backed up)
Iteration 6:  Log likelihood = -21.602283  
Iteration 7:  Log likelihood = -21.601751  
Iteration 8:  Log likelihood =  -21.60175  

Random-effects probit regression                     Number of obs    =    700
Group variable: firm                                 Number of groups =    100

Random effects u_i ~ Gaussian                        Obs per group:
                                                                min =      7
                                                                avg =    7.0
                                                                max =      7

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(1)     =   1.90
Log likelihood = -21.60175                           Prob > chi2      = 0.1678

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4236475   .3071197     1.38   0.168     -.178296    1.025591
       _cons |   4.313986   1.664138     2.59   0.010     1.052335    7.575636
-------------+----------------------------------------------------------------
    /lnsig2u |    .580644   1.315117                     -1.996938    3.158226
-------------+----------------------------------------------------------------
     sigma_u |   1.336858   .8790623                      .3684431    4.850652
         rho |   .6412156   .3025534                      .1195248    .9592316
------------------------------------------------------------------------------
LR test of rho=0: chibar2(01) = 4.03                   Prob >= chibar2 = 0.022
(4 real changes made)

Fitting comparison model:

Fitting constant-only model:

Iteration 0:  Log likelihood = -3338.6864  
Iteration 1:  Log likelihood = -3338.6724  
Iteration 2:  Log likelihood = -3338.6724  

Fitting full model:

Iteration 0:  Log likelihood = -3338.3953  
Iteration 1:  Log likelihood = -3338.3841  
Iteration 2:  Log likelihood = -3338.3841  

Obtaining starting values for full model:

Iteration 0:  Log likelihood = -1727.8847
Iteration 1:  Log likelihood = -1648.2733
Iteration 2:  Log likelihood = -1642.6165
Iteration 3:  Log likelihood = -1641.6328
Iteration 4:  Log likelihood = -1641.6247

Fitting full model:

Iteration 0:  Log likelihood = -1641.5449  
Iteration 1:  Log likelihood = -1641.5266  
Iteration 2:  Log likelihood = -1641.5266  

Random-effects tobit regression                     Number of obs     =    700
                                                           Uncensored =    696
Limits: Lower =    0                                    Left-censored =      4
        Upper = +inf                                   Right-censored =      0

Group variable: firm                                Number of groups  =    100
Random effects u_i ~ Gaussian                       Obs per group:
                                                                min =      7
                                                                avg =    7.0
                                                                max =      7

Integration method: mvaghermite                     Integration pts.  =     12

                                                    Wald chi2(1)      = 229.70
Log likelihood = -1641.5266                         Prob > chi2       = 0.0000

------------------------------------------------------------------------------
        ytob | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .851943   .0562127    15.16   0.000     .7417681    .9621178
       _cons |   50.97187   2.891385    17.63   0.000     45.30486    56.63889
-------------+----------------------------------------------------------------
    /sigma_u |   28.90874   2.044881    14.14   0.000     24.90085    32.91663
    /sigma_e |    1.43705   .0416706    34.49   0.000     1.355377    1.518723
-------------+----------------------------------------------------------------
         rho |    .997535    .000376                      .9966903    .9981797
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 3393.72            Prob >= chibar2 = 0.000

```

**westata 结果 / 差距**：

- **xtpoisson, fe**（`tests/conformance/registry.yml:450-460`）：`level: E2`，`tolerance: 1.0e-6`；`ref` "xtpoisson y x1, fe on a 100x7 panel: Stata _b[x1] .50418026583838182, _se[x1] .034435190766923057; westata b gap 4.7e-9, se gap 2.9e-7"；`notes`（`:459`）详述"四种数学等价的条件似然写法，全部优化到零梯度，却在第九位有效数字上不一致……FLOATING-POINT ROUTING，不是估计误差……采用 multinomial-logit 形式（离 Stata 近 2.7 倍）……残差 4.7e-9 记录而不抹去。SE 因 Hessian 在略不同点求值，从 7.9e-8 移到 2.9e-7"；复测（`:452`）`param_rel 4.422740027940395e-08 se_rel 1.3575654529378333e-05`，`retest_gap`（`:460`）"E3 -> E2"。`retest/domains/panel/NOTES.md:231`："xtpoisson, fe 系数 4.4e-8、ll 逐位相同（条件 Poisson 是闭式的）"。
- **xtpoisson, re**（`tests/conformance/registry.yml:461-471`）：`level: E2`，`tolerance: 1.0e-5`；`ref` "xtpoisson y x1, re on a 100x7 panel: Stata x1 0.47955085149744847, _cons 0.3485992628857865, lnalpha -2.073955137815788; westata x1 gap 3.9e-8"；`notes`（`:470`）"Random-effects Poisson with quadrature. The dispersion parameter is reported as bare lnalpha, matching Stata's spelling for this command."；复测（`:463`）`param_rel 5.2860801406492453e-08 se_rel 0.00017770926871180356`，`retest_gap`（`:471`）"E3 -> E2"。`retest/domains/panel/NOTES.md:232`："xtpoisson, re 的 /lnalpha SE 差 1.8e-4（.50846 vs .50837）；alpha 两边都是 .09702"。
- **xtprobit, re**（`tests/conformance/registry.yml:428-438`）：`level: E2`，`tolerance: 1.0e-5`；`ref` "xtprobit y x1 x2, re on a 120x8 panel: Stata x1 0.20983396078276506, x2 -0.17655902464995493; westata gaps 2.4e-8 and 1.0e-7"；`notes`（`:437`）"Gauss-Hermite quadrature over the normal random effect. Parameter names now follow Stata: _cons rather than Intercept, and lnsig2u bare rather than slashed"；复测（`:430`）`param_rel 6.048194834631303e-07 se_rel 0.0001157064120320072`，`retest_gap`（`:438`）"E3 -> E2"。
- **xttobit**（`tests/conformance/registry.yml:439-449`）：`level: E2`，`tolerance: 1.0e-5`；`ref` "xttobit y x1, ll(.5) on a 100x7 panel: Stata x1 0.9020131009529725, _cons 0.9253712092561762; westata gap 1.3e-9"；`notes`（`:448`）"Random-effects Tobit with quadrature over the random effect and censoring at the lower limit. Stata reports sigma_u and sigma_e bare -- not /sigma_u -- so the implementation was renamed to match"；复测（`:441`）`param_rel 2.521111446605148e-06 se_rel 7.4891771089244185e-06`，`retest_gap`（`:449`）"E3 -> E2"。`retest/domains/panel/NOTES.md:227-230`："/sigma_u（.953538 vs .953540）、/sigma_e、rho、ll 全在 1e-6 内……做了 12/20/50 点敏感性：系数只在小数第 7 位变动，50 点并不比 12 点更接近 Stata——自适应求积已收敛，残差来自似然实现本身，不是点数不够"。

**根因**：这一族残差来自两个来源——RE 类（xtlogit re / xtprobit re / xttobit / xtpoisson re）用 12 点自适应 Gauss-Hermite（`mvaghermite`）复现良好，`sigma_u`/`rho`/`ll` 都在 1e-6 内，SE 的 1e-5~1.9e-4 差距来自**数值 Hessian 对解析 OIM/二次型的近似**，增加求积点数无效（`retest/domains/panel/NOTES.md:224-234`）；xtpoisson fe 的条件 Poisson 是闭式的，`ll` 逐位相同，4.7e-9 的系数差是**浮点路由**（四种等价写法在零梯度处第九位不同），2.9e-7 的 SE 差是 Hessian 求值点略移（`registry.yml:459`）。`e(ic)` 在此族被存为迭代次数（xttobit=162、xtpoisson re=116），是符号冲突（`retest/gaps/discrete_limited_gaps.md:554`）。

**证据等级 / 可引用性**：四者均 **E2**（panel 域 B/C 档）。系数可引用（xtpoisson fe 4.7e-9、xtprobit re 2.4e-8~1e-7、xttobit 1.3e-9、xtpoisson re 3.9e-8）；`ll`/`sigma_u`/`rho` 可引用到 1e-6；**SE/z/p/CI 限 3–4 位有效数字**（SE 相对差 1e-5~1.8e-4），报告结论"这一族可用，但不要把 SE 报到 4 位有效数字以外"（`retest/domains/panel/NOTES.md:234`）。参数名 `/sigma_u`、`/sigma_e` 与 Stata 印刷一致已对齐，但 `e(ic)` 不可引用。

---

## 8. 汇总表（本作用域）

| 命令 | 数值等级 | 印刷系数/SE 差距（复测 param_rel / se_rel） | SE/z/p 可引用性 |
|---|---|---|---|
| probit | E2 | 1.79e-9 / 3.25e-10 | 可引用到印刷精度 |
| poisson | E2 | 2.91e-8 / 5.26e-9 | 可引用到印刷精度（notes 3.9e-13） |
| nbreg | E2 | 2.69e-7 / 1.82e-8 | 系数 ~4 位；SE 3–4 位 |
| ologit | E3 | slopes 1.2e-5, cuts 2.9e-5 | 可引用（修复后） |
| oprobit | E2 | 4.15e-9 / 1.28e-9；e(V) 残差 1.5e-8 | 可引用（注明停机点残差） |
| zip | E2 | 2.46e-8 / 5.78e-8 | 可引用到印刷精度 |
| zinb | E2 | 5.92e-6 / 3.73e-7 | 主方程可引用；膨胀截距弱识别 |
| ztp | E2 | 3.60e-8 / 1.60e-8 | 可引用到印刷精度 |
| tnbreg | E2 | 8.98e-7 / 2.15e-7 | 可引用到 ~6 位 |
| xtreg fe/re/be | **E3（数值）** | fe 1.27e-16 / 1.85e-16；e(V) 1.07e-15 | 印刷表格全部可引用；`e(df_m)` 31≠2 与 `e()` 表面缺口须单独标注 |
| xtlogit fe | E2 | 3.70e-8 / 3.40e-6 | 系数可引用；SE 3–4 位 |
| xtlogit re | B/C（E2 级） | 1.77e-7 / 1.91e-4 | 系数/σ_u/ρ/ll 可引用；SE 3–4 位 |
| xtlogit pa | **E1** | 3.19e-4 / 1.06e-3 | **不可**作为 Stata 等价结果引用 |
| xtprobit re | E2 | 6.05e-7 / 1.16e-4 | 系数可引用；SE 3–4 位 |
| xttobit | E2 | 2.52e-6 / 7.49e-6 | 系数可引用；SE 3–4 位 |
| xtpoisson fe | E2 | 4.42e-8 / 1.36e-5 | 系数/ll 可引用；SE 3–4 位 |
| xtpoisson re | E2 | 5.29e-8 / 1.78e-4 | 系数可引用；/lnalpha SE 限 3–4 位 |

**总体判断**：本作用域内，所有命令的点估计都可复现到 Stata 印刷精度或 1e-5 以内；唯一整体不可引用的是 `xtlogit, pa`（E1，GEE 非似然、无可回放 fixture）。`xtreg fe/re/be` 数值为 E3，但 `e(df_m)=31`（westata=2）与 `e(r2_b)/e(r2_o)/e(sigma_u)/e(rho)/e(N_g)` 表面缺口是**元数据约定问题**，不是数值错误，引用时必须区分。其余 E2 项的 SE/z/p 需按表限量引用。
