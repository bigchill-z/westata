# westata 审计报告 — 时间序列与有限因变量/分位数命令（完整 Stata 脚本 + 完整打印输出）

**证据来源与口径说明**

- 所有 `stata` 脚本块与完整输出块均逐字复制自 `evidence/stata_complete_output.txt`（StataNow 19.5 MP 实测），未改写、未节选。
- westata 数字与差距来自 `tests/conformance/registry.yml`（`level:` 为记录的证据等级；`# retest:` 与 `retest_gap:` 为独立复测档位）、`retest/REPORT.md`（修复前基线）、`retest/FIX_REPORT.md`（修复后），以及 `retest/domains/tseries/NOTES.md`、`retest/domains/limited_quantile/NOTES.md`、`retest/domains/systems_causal/NOTES.md` 的逐条归因。
- 档位：A ≤1e-9（机器精度）/ B ≤1e-6 / C ≤1e-3 / D ≤1e-2 / E >1e-2；相对差 = max(|westata−Stata|/max(|Stata|,1e-12))，逐参数取最大。
- **重要时间线**：registry 的 `level:`/`retest_gap:` 与 `REPORT.md` 记录的是**修复前**状态；`FIX_REPORT.md` 记录的是**修复后**状态。两者我都列出，避免把已修复项误报为当前缺陷。
- 证据分组按原始文件：一个证据小节含多条命令时，脚本/输出只复现一次，随后逐命令列差距。

---

### arima y_ar, arima(1,0,0)（E1，停机点差距）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:828-835`

```stata
clear
set seed 20261031
set obs 400
gen int t = _n
tsset t
gen double y_ar = 0
replace y_ar = 0.57*L.y_ar + rnormal() if _n > 1
arima y_ar, arima(1,0,0)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:837-868`

```text
Number of observations (_N) was 0, now 400.

Time variable: t, 1 to 400
        Delta: 1 unit
(399 real changes made)

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -550.42992  
Iteration 1:  Log likelihood = -550.42858  
Iteration 2:  Log likelihood = -550.42856  

ARIMA regression

Sample: 1 thru 400                              Number of obs     =        400
                                                 Wald chi2(1)      =     251.18
Log likelihood = -550.4286                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
        y_ar | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_ar         |
       _cons |   .0130985   .1205193     0.11   0.913     -.223115    .2493119
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |    .600946   .0379176    15.85   0.000     .5266289    .6752632
-------------+----------------------------------------------------------------
      /sigma |   .9575251   .0310599    30.83   0.000     .8966488    1.018401
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

**westata 结果 / 差距**

- 证据等级 `E1`，tolerance `1e-4`（`registry.yml:154-157`）。独立复测：`# retest: worst tier D over 5 row(s); example 'arima: ARIMA(1,0,0) with constant' param_rel 0.002735324020059039 se_rel 6.678050578344794e-05`（`registry.yml:156`）；`retest_gap: … E3 → E1; worst tier D, 5 rows`（`registry.yml:170`）。
- 修复前逐模型：ARIMA(1,0,0)+c 系数 **2.735e-03**（出现在常数项，绝对差 1.92e-05）、SE 6.68e-05、ll/aic/bic 3.79e-10/3.76e-10/3.71e-10；ARIMA(1,1,1)+drift 系数 1.391e-03；SARIMA(1,0,0)(0,0,1,4) 系数 5.461e-03（`tseries/NOTES.md:27-31, 90-96`）。
- `e(N)` 约定：`d=1` 时 Stata 299 / westata 300（`tseries/NOTES.md:107`）；**修复后已对齐**（`FIX_REPORT.md:65` V5：`300 vs 299 → 精确相等，6 个模型，A`）。
- 系数停机点残差未修至 A：`REPORT.md:193-195`「ll/aic/bic 全在 1e-10 ~ 1.5e-9 … 同一似然面上的停机点差异，最大差恰在最平坦的常数/漂移项。不影响显著性」。

**根因**：statsmodels 与 Stata 最大化的是同一似然面（在 Stata 参数点用 statsmodels `loglike()` 求值逐位等于 Stata 的 `e(ll)`），但停机点相差约 1e-7，被最平坦方向（常数/漂移项）放大为 2.7e-3 ~ 5.5e-3（`tseries/NOTES.md:98-102`）。早期 `enforce_stationarity=False` 曾造成 1.9e-3 的 40 倍恶化，移除后为本水平（`registry.yml:165`）。

**证据等级 / 可引用性**：**E1**（`registry.yml:155`）。点估计与 SE 在 C/D 档，但 `z`/`p` 因常数项最平坦方向偏移 <1e-4 而不翻转（`tseries/NOTES.md:102`）；可引用到约 4 位有效数字，ll/aic/bic 可到 9 位。**接口缺口**：`ARIMA.fit(cov_type=...)` 只接受 `"nonrobust"`，Stata 的 `vce(robust)/vce(opg)` 无法复现（`tseries/NOTES.md:265`）。

---

### arch yg, arch(1) garch(1) / arch(1)（E2，z/p 不可引用）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:875-883`

```stata
clear
set seed 20261032
set obs 600
gen int t = _n
tsset t
gen double e = rnormal()
gen double yg = 0.5*e + 0.5*e[_n-1]
arch yg, arch(1) garch(1)
arch yg, arch(1)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:885-954`

```text
Number of observations (_N) was 0, now 600.

Time variable: t, 1 to 600
        Delta: 1 unit
(1 missing value generated)

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -614.81171  
Iteration 1:  Log likelihood = -609.59003  
Iteration 2:  Log likelihood = -608.97703  
Iteration 3:  Log likelihood = -608.87034  
Iteration 4:  Log likelihood = -608.84509  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -608.84208  
Iteration 6:  Log likelihood = -608.84038  
Iteration 7:  Log likelihood = -608.84038  

ARCH family regression

Sample: 2 thru 600                              Number of obs     =        599
                                                 Wald chi2(.)      =          .
Log likelihood = -608.8404                      Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
          yg | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yg           |
       _cons |  -.0395682   .0288564    -1.37   0.170    -.0961257    .0169892
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .2359321    .070481     3.35   0.001     .0977919    .3740722
             |
       garch |
         L1. |  -.0724513   .1706164    -0.42   0.671    -.4068534    .2619507
             |
       _cons |   .3879232   .0873841     4.44   0.000     .2166535     .559193
------------------------------------------------------------------------------

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -609.55685  
Iteration 1:  Log likelihood = -609.13149  
Iteration 2:  Log likelihood = -608.94687  
Iteration 3:  Log likelihood = -608.93647  
Iteration 4:  Log likelihood = -608.93218  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -608.93129  
Iteration 6:  Log likelihood = -608.93093  
Iteration 7:  Log likelihood = -608.93093  

ARCH family regression

Sample: 2 thru 600                              Number of obs     =        599
                                                 Wald chi2(.)      =          .
Log likelihood = -608.9309                      Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
          yg | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yg           |
       _cons |  -.0397067   .0285253    -1.39   0.164    -.0956153    .0162018
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .2381544   .0710514     3.35   0.001     .0988963    .3774126
             |
       _cons |    .354103     .02755    12.85   0.000     .3001061       .4081
------------------------------------------------------------------------------
```

**westata 结果 / 差距**

- 证据等级 `E2`，tolerance `5.0e-2`（`registry.yml:975-977`）。参考对比（另一 DGP，800 obs）：Stata b `[mu -0.040745987731, alpha 0.116921861394, beta 0.780018069780, omega 0.081835127984]`，westata gaps **4.7e-04 / 1.2e-03 / 2.8e-03 / 1.5e-03**；SE `[0.029336114, 0.037699677, 0.079961894, 0.041705752]`，gaps **9.2e-05 / 9.8e-03 / 3.4e-02 / 1.6e-02**（`registry.yml:980-982`）。
- 独立复测（600 obs）：GARCH(1,1) 参数最大 **1.068e-02 (E)**、SE **2.782e-01 (E)**；`arch(1)` 参数 4.856e-04 (C)、SE 1.017e-01 (E)（`tseries/NOTES.md:79-80, 217-226`）。
- 两条独立成因（同文件 `:228-245`）：(a) Stata 用 `e(vcetype)="OPG"`，westata 继承 `arch` 包默认 `"robust"`，其 SE 与 arch `cov_type="robust"` **逐位相同**（相对差 0.0）；Stata SE `[0.03740327, 0.03264898, 0.03725869, 0.05761018]`，`cov_type="classic"` 也复现不了。(b) presample `h₀` 不同——Stata 用 `e(archi)`，arch 包用指数 backcast；交叉验证表显示各自在各自目标函数下更优，故**是两个不同目标函数而非停机点差异**。
- **修复后**（`FIX_REPORT.md:66` V6）：`arch` 默认改 `cov_type="opg"` + `presample="stata"`，SE 2.78e-1 → **1.5e-4**、参数 → **1.8e-4（B 档）**；`GARCH.fit` 行为变化见 `FIX_REPORT.md:110`。
- 参数名不对齐：Stata `r:_cons, ARCH:L.arch, ARCH:L.garch, ARCH:_cons`；westata `mu, alpha[1], beta[1], omega`（`registry.yml:985`）。

**根因**：VCE 约定（OPG vs robust）与 presample `h₀` 共同造成——前者直接放大 SE 达 28%，后者改变似然目标使点估计落在 1e-2 量级差异。原 registry 归因「优化器/rescaling 不同」已被推翻：`rescale` 已显式关掉（`tseries/NOTES.md:278`）。

**证据等级 / 可引用性**：**E2**（`registry.yml:976`）。**修复前 SE/z/p 明确不可引用**（`REPORT.md:447`：「GARCH 的 z 统计量 … 与 Stata OPG 差 28%」）；修复后 SE 差 1.5e-4 属 B 档，z/p 可谨慎引用但不可声称机器精度。`arch` 不存 `e(aic)/e(bic)`，须 `estat ic` → `r(S)`（`tseries/NOTES.md:248`）。`vce(robust)` 在 westata 无 `cov_type` 接口（`tseries/NOTES.md:288`）。

---

### pperron y1（E2，带宽规则）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:961-968`

```stata
clear
set seed 20261033
set obs 400
gen int t = _n
tsset t
gen double y1 = 0
replace y1 = L.y1 + rnormal() if _n>1
pperron y1
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:970-988`

```text
Number of observations (_N) was 0, now 400.

Time variable: t, 1 to 400
        Delta: 1 unit
(399 real changes made)

Phillips–Perron test for unit root       Number of obs   = 399
Variable: y1                             Newey–West lags =   5

H0: Random walk without drift, d = 0

                                       Dickey–Fuller
                   Test      -------- critical value ---------
              statistic           1%           5%          10%
--------------------------------------------------------------
 Z(rho)          -5.967      -20.419      -14.000      -11.200
 Z(t)            -1.586       -3.448       -2.874       -2.570
--------------------------------------------------------------
MacKinnon approximate p-value for Z(t) = 0.4907.
```

**westata 结果 / 差距**

- 证据等级 `E2`，tolerance `1e-3`（`registry.yml:1042-1045`）。参考对比（**另一随机游走样本/seed**，非上面证据脚本）：`pperron y1 on a 400-observation random walk: Stata prints Newey-West lags = 5 and Z(t) = -1.953; westata -1.953113 with lags=5`（`registry.yml:1048`）；带宽规则 `floor(4*(n/100)^(2/9))`（`registry.yml:1050`）。
- 修复前记录差距 1.6e-2「**NEVER an estimator problem**」——westata 让 arch 自选带宽，取了不同值（`registry.yml:1053`）。
- 独立复测（`tseries/NOTES.md:45-48, 71-78, 179-184`）：`pperron y_rw` 默认 NW=5 系数差 **2.055e-13 (A)**、`lags(3)` 1.786e-13、`trend` 5.007e-14、`pperron y_ar` 1.561e-15；`Z(t)` 0.4445865349487736 vs westata 0.4445865349486822，p 0.983087891438 两边相同。`REPORT.md:181` 将 `pperron` 四组列入整条 A 档。
- 上面证据脚本的 `Z(t)=-1.586`、`p=0.4907` 是 `seed 20261033` 那次抽样；registry 的 `-1.953` 是另一次抽样，**二者不可混比**。

**根因**：带宽选择约定，不是估计量。Stata 把 `Newey-West lags = 5` 直接印在输出里，规则为 `floor(4·(n/100)^(2/9))`；westata 套用该规则后达 A 档（`registry.yml:1053`；`tseries/NOTES.md:184`）。

**证据等级 / 可引用性**：**E2**（`registry.yml:1043`），但统计量/p 值实测 A 档，**可引用**。同小节的 `kpss` 不可引用：StataNow 19.5 已移除该命令（r(199)），复测用的是 SSC 第三方包 `kpss v1.2.3`（Baum），其 H0 与 dfuller/pperron 相反且不给 p 值（`registry.yml:1053`；`tseries/NOTES.md:200-212`；`REPORT.md:467`）。

---

### var y1 y2, lags(1) + varsoc（E2，信息准则）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:995-1003`

```stata
clear
set seed 20261034
set obs 400
gen int t = _n
tsset t
gen double y1 = rnormal()
gen double y2 = rnormal()
var y1 y2, lags(1)
varsoc y1 y2, maxlags(4)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1005-1044`

```text
Number of observations (_N) was 0, now 400.

Time variable: t, 1 to 400
        Delta: 1 unit

Vector autoregression

Sample: 2 thru 400                              Number of obs     =        399
Log likelihood =  -1110.668                     AIC               =   5.597335
FPE            =   .9245777                     HQIC              =   5.621092
Det(Sigma_ml)  =   .8971843                     SBIC              =    5.65732

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    3     1.00622   0.0017   .6946232   0.7066
y2                    3     .948481   0.0074   2.991188   0.2241
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |  -.0143131   .0499719    -0.29   0.775    -.1122563      .08363
             |
          y2 |
         L1. |   .0413181   .0527606     0.78   0.434    -.0620908    .1447271
             |
       _cons |   .0735051   .0503593     1.46   0.144    -.0251974    .1722075
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |  -.0810833   .0471045    -1.72   0.085    -.1734065    .0112398
             |
          y2 |
         L1. |    .008477   .0497332     0.17   0.865    -.0889983    .1059523
             |
       _cons |  -.0305393   .0474697    -0.64   0.520    -.1235782    .0624995
------------------------------------------------------------------------------
option maxlags() not allowed
```

> 注意：证据脚本中 `varsoc y1 y2, maxlags(4)` **被 Stata 拒绝**（`option maxlags() not allowed`），因此本节捕获的"信息准则"只有 `var` 输出头部的 AIC 5.597335 / FPE .9245777 / HQIC 5.621092 / SBIC 5.65732，没有 `varsoc` 的 lag-order 表。独立复测中的选阶对比用的是 `var_select_order y1 y2, maxlag(3)`（`tseries/NOTES.md:21, 129-135`）。

**westata 结果 / 差距**

- 证据等级 `E2`，tolerance `1e-12`（`registry.yml:963-966`）；`retest_gap … E3 → E2; worst tier C, 9 rows`（`registry.yml:974`）。
- 系数：VAR(1) **8.451e-14 (A)**、VAR(2) 1.030e-14（A）（`tseries/NOTES.md:33, 111`）。修复前 SE 5.055e-03 (D)、`e(Sigma)` 1.014e-02 (E)、Granger 1.003e-02 (E)；归一后 SE 2.899e-16、`e(Sigma)` 3.252e-15、Granger 2.057e-15（A）（`tseries/NOTES.md:34-39, 114-127`）。
- 信息准则尺度：Stata 是 `(-2·ll + penalty)/T`（含正态化常数 `neqs·(ln2π+1) = 5.675754132818691`），statsmodels 是 `ln|Sigma_ml| + penalty/T`；去常数后 AIC 7.581e-07 / BIC 8.467e-07 / HQIC 7.412e-07（B，受 Stata 只打 5 位小数限制），FPE 直接比 **2.297e-06 (C)**；**选阶两侧全选 lag 1**（`tseries/NOTES.md:21-25, 129-134`）。`registry.yml:965` 记 `var: varsoc lag-order criteria, FPE (scale-free, exact) param_rel 2.296684944822417e-06`。
- `SBIC` 列名陷阱：Stata 列叫 `SBIC`，statsmodels 叫 `BIC`，按 `BIC` 取会得到假缺失（`tseries/NOTES.md:134`）。
- **Stata `lags(#)` 是 numlist**：`lags(2)` 只用第 2 阶滞后（6 个系数），westata `lags=2` 是 VAR(2)（10 个系数）；必须写 `lags(1/2)` 才对应（`tseries/NOTES.md:252-257`；`REPORT.md:209-210`）。
- 修复后（`FIX_REPORT.md:61-62`）：V1 VAR SE/`e(Sigma)`/`e(V)` → 2.8e-16 / 1.8e-13（A）；V2 Granger 默认改 Wald chi2 → 1.6e-15（A）；行为变化见 `FIX_REPORT.md:108-109`。

**根因**：Stata 的 `var` 用**每方程** ML 残差方差（除以 T），statsmodels 用无偏 `T−k_eq`；比值与 `sqrt((T−k_eq)/T)` 逐位相同（VAR(1) 0.9949706303122452）。Granger 另有 F vs Wald chi2 的接口差异。信息准则只是水平尺度平移，选阶一致。

**证据等级 / 可引用性**：**E2**（`registry.yml:964`）。系数与修复后 SE 可引用到 A/B；原始 westata `select_order()` 的数值**不可直接引用**（尺度差常数），须先去正态化常数并注意 `SBIC→BIC` 映射。

---

### tobit mpg weight, ll(0)（E2，sigma SE / df）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1051-1053`

```stata
clear
sysuse auto, clear
tobit mpg weight, ll(0)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1055-1082`

```text
(1978 automobile data)

Refining starting values:

Grid node 0:  Log likelihood = -195.38869

Fitting full model:

Iteration 0:  Log likelihood = -195.38869  
Iteration 1:  Log likelihood = -195.38869  

Tobit regression                                    Number of obs     =     74
                                                            Uncensored =     74
Limits: Lower =    0                                    Left-censored =      0
        Upper = +inf                                   Right-censored =      0

                                                     LR chi2(1)        =  78.01
                                                     Prob > chi2       = 0.0000
Log likelihood = -195.38869                         Pseudo R2         = 0.1664

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005108   -11.76   0.000    -.0070268   -.0049906
       _cons |   39.44028   1.592043    24.77   0.000     36.26735    42.61322
-------------+----------------------------------------------------------------
   var(e.mpg)|   11.50634   1.891631                      8.291672    15.96733
------------------------------------------------------------------------------
```

**westata 结果 / 差距**

- 证据等级 `E2`，tolerance `1e-6`（`registry.yml:140-143`）；`# retest: worst tier B over 3 row(s); example 'tobit ul(2.5)' param_rel 4.925193387779237e-09 se_rel 6.847302660765614e-10`（`registry.yml:142`）；`retest_gap … E3 → E2; worst tier B, 3 rows`（`registry.yml:153`）。
- 设计系数 SE 6.4e-7、斜率 8.5e-8（`registry.yml:151`）；**唯一失败项是 `/sigma` 的标准误**：ll 5.43e-02 (E)、ul 1.62e-02、双边 6.65e-02（`limited_quantile/NOTES.md:19-23`；`REPORT.md:166`）。
- 参数化差异：Stata 报 `var(e.y)`，westata 报 `/sigma`，比较时须平方（`registry.yml:151`）。
- 证据链（`limited_quantile/NOTES.md:58-83`）：`Stata var(e.y)=0.8589706557, se(var)=0.0858683272 → se(sigma)=0.0406037441, se(lnsigma)=0.0383998173`；`westata se(/sigma)=0.0383997360`；与 `(b,lnσ)` Hessian 相对差 **0.00e+00**，与 `(b,σ)` 差 **5.43e-02**；`westata_se/stata_se(σ) = 0.945719091 ≈ 1/σ̂ = 0.945721083`。后果：σ 的 z 被放大 1/σ 倍（7.9%）。
- `e(df_r)` 71 vs Stata 72（`REPORT.md:259`）。
- 修复后（`FIX_REPORT.md:41-42`）：T1 `/sigma` SE 5.4e-2 → **5.1e-8 (A)**；T2 `e(df_r)` 逐位相等；postest 侧 stdf 与 SE 亦修复（`:56, :57`）。

**根因**：`Tobit.fit` 把 `params` 末项换成 σ（`np.exp(theta[k])`），但 `cov` 仍是 `theta`（lnσ）参数化下 `_observed_information` 的结果，**未做 delta 变换**（`limited_quantile/NOTES.md:73-74`）。df 差是 Stata 的 `df_m` 只数斜率、σ 不耗自由度。

**证据等级 / 可引用性**：**E2**（`registry.yml:141`）。修复前 `/sigma` 的 SE/z/p/CI **不可引用**（这是 P0 缺陷，`REPORT.md:280`；`REPORT.md:442` 明确「不要用 `bse['/sigma']`」）；修复后系数与 SE 均 A 档，可引用。注意 westata `Tobit.fit` 只支持 `cov_type='nonrobust'`（`limited_quantile/NOTES.md:360`）。

---

### truncreg y x1, ll(0) / intreg lo hi x1（E2，截断与区间）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1089-1097`

```stata
clear
set seed 20261035
set obs 500
gen double x1 = rnormal()
gen double y = 1 + 1.5*x1 + rnormal()
truncreg y x1, ll(0)
gen double lo = y - 0.2
gen double hi = y + 0.2
intreg lo hi x1
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1099-1154`

```text
Number of observations (_N) was 0, now 500.
(157 obs truncated)

Fitting full model:

Iteration 0:  Log likelihood = -417.49575  
Iteration 1:  Log likelihood = -405.41563  
Iteration 2:  Log likelihood = -404.87312  
Iteration 3:  Log likelihood = -404.87273  
Iteration 4:  Log likelihood = -404.87273  

Truncated regression
Limit: Lower =    0                             Number of obs     =        343
       Upper = +inf                             Wald chi2(1)      =     316.15
Log likelihood = -404.87273                     Prob > chi2       =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.469797    .082663    17.78   0.000      1.30778    1.631813
       _cons |   .9666631   .0988747     9.78   0.000     .7728722    1.160454
-------------+----------------------------------------------------------------
      /sigma |   1.007371    .050592    19.91   0.000     .9082123    1.106529
------------------------------------------------------------------------------

Fitting constant-only model:

Iteration 0:  Log likelihood = -1491.1973  
Iteration 1:  Log likelihood = -1491.1933  
Iteration 2:  Log likelihood = -1491.1933  

Fitting full model:

Iteration 0:  Log likelihood = -1172.4491  
Iteration 1:  Log likelihood = -1172.4135  
Iteration 2:  Log likelihood = -1172.4135  

Interval regression                                 Number of obs     =    500
                                                            Uncensored =      0
                                                         Left-censored =      0
                                                        Right-censored =      0
                                                        Interval-cens. =    500

                                                     LR chi2(1)        = 637.56
Log likelihood = -1172.4135                         Prob > chi2       = 0.0000

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.522722   .0424036    35.91   0.000     1.439612    1.605831
       _cons |   .9131996   .0451641    20.22   0.000     .8246795     1.00172
-------------+----------------------------------------------------------------
    /lnsigma |   .0030198   .0320396     0.09   0.925    -.0597766    .0658163
-------------+----------------------------------------------------------------
       sigma |   1.003024   .0321365                      .9419749    1.068031
------------------------------------------------------------------------------
```

**westata 结果 / 差距（逐命令）**

- **truncreg**：证据等级 `E2`，tolerance `1e-3`（`registry.yml:254-257`）；`retest … worst tier C over 3 row(s); example 'truncreg ll(0)' param_rel 1.050389859181819e-07 se_rel 6.7444680034730514e-06`（`registry.yml:256`）；独立复测系数 1e-8~1.6e-6、SE 1.6e-6~8.3e-5，全 C 档（`limited_quantile/NOTES.md:23-26, 85-93`）。样本一致性核对：Stata `e(N)=250`、`st.nobs()=500`，westata `nobs=250`、`e(n_truncated)=250`。
- **intreg**：证据等级 `E2`，tolerance `1e-3`（`registry.yml:266-269`）；`# retest … 'intreg interval model' param_rel 2.8756986788692447e-09 se_rel 2.01359421059846e-06`（`registry.yml:268`）；独立复测系数 2.9e-9 (B)、SE 2.0e-6 (C)（`limited_quantile/NOTES.md:26, 95-102`）。Stata `e(b)` 列名 `['x1','x2','_cons','_cons']`——`/lnsigma` 复用 `_cons` 标签，按名对齐会失败，须按打印行序重命名（`limited_quantile/NOTES.md:98-102`）。
- 两者均**未列入需修复的 24 项缺陷**（`FIX_REPORT.md`），旧结论站得住（`REPORT.md:173`）。

**根因**：不同优化器收敛路径（westata 走 statsmodels Newton + 放宽 tol，Stata 用自带 Newton），`ll` 差 2e-7 量级印证是收敛精度而非公式错误（`limited_quantile/NOTES.md:87-91`）。

**证据等级 / 可引用性**：两者均 **E2**（`registry.yml:255, 267`），但实测 C 档，`z`/`p` 可用到约 4 位有效数字（`REPORT.md:434` 将 truncreg/intreg 列入「可用但不要引用超过 4 位有效数字的 SE」）。`vce(robust)` 不支持（`limited_quantile/NOTES.md:362`）。

---

### rreg price weight length, nolog（E1，biweight SE）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1161-1163`

```stata
clear
sysuse auto, clear
rreg price weight length, nolog
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1165-1177`

```text
(1978 automobile data)

Robust regression                               Number of obs     =         74
                                                F(  2,        71) =       3.66
                                                Prob > F          =     0.0306

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.6670513   .5687771    -1.17   0.245    -1.801161     .467058
      length |   37.72365   19.85283     1.90   0.061    -1.861776    77.30907
       _cons |  -93.82767   2183.281    -0.04   0.966    -4447.166    4259.511
------------------------------------------------------------------------------
```

**westata 结果 / 差距**

- 证据等级 `E1`，tolerance `2.0e-2`（`registry.yml:379-382`）；`# retest: worst tier D over 5 row(s); example 'rreg final biweight case weights' param_rel 0.0010310457398488798 se_rel nan`（`registry.yml:381`）；`retest_gap … E3 → E1; worst tier D, 5 rows`（`registry.yml:390`）。
- 旧 registry 对比（另一 DGP，400 obs，5% scale-30 污染）：Stata `x1 2.014204, x2 -.5340517, _cons .9933214`；westata 系数 2.0144573 / -.5341 / .9933；SE `.0548424 / .0543542 / .0545657` vs Stata `.0564219 / .0525755 / .0545107`，即 **-2.8% / +3.4% / +0.1%**，`e(F)` 差 0.8%（`registry.yml:385, 388`）。
- 独立复测推翻该归因：系数 2.7e-4–2.2e-3（C/D），SE **E 档 1.54e-1–2.97e-1**（`limited_quantile/NOTES.md:20, 40-43, 242-250`）。**关键发现**：Stata 的 rreg SE 根本不用 pseudovalue，而是闭式

  ```
  se(b_j) = e(rmse) · sqrt([(X'X)⁻¹]_jj)   （X 为未加权原始设计，含常数）
  e(rmse) = sqrt(e(rss)/(n−k))
  ```

  在四个数据集上复现到 1.9e-16 / 1.1e-16 / 1.2e-16 / 2.3e-14（`limited_quantile/NOTES.md:252-260`）。westata 的 STR leave-one-out pseudovalue 实现本身正确（独立重实现逐位复现其三个数），**错的是方差定义**（`limited_quantile/NOTES.md:261-269`）。
- 权重一致：`sum(w)` 368.6395 vs 368.5906（差 0.013%），`max|Δw|=1.35e-3`，相关 0.99999897（`limited_quantile/NOTES.md:247-250`）。
- 修复后（`FIX_REPORT.md:46`）：T7 SE 2.06e-1 → **2.7e-11 (A)**；但**行为变化**（`FIX_REPORT.md:103-105`）：默认 `tolerance=0.01`（Stata 默认）、`e(mss/rss/rmse/r2/F)` 改为「调整后响应的未加权回归」、Huber 常数改为 `2·median(|e−med e|)`（旧 1.345，系数差 7.9e-3，属不同估计量）。

**根因**：方差定义选错——westata 用 Street-Carroll-Ruppert pseudovalue，Stata 用闭式 Regress 型 `e(rmse)·sqrt(diag((X'X)⁻¹))`；旧 registry 归因为「`[R] rreg` 没写清留一构造」被实测推翻（`REPORT.md:334`；`limited_quantile/NOTES.md:266-269`）。

**证据等级 / 可引用性**：**E1**（`registry.yml:380`）。修复前 SE/z/p/CI **不可引用**（P0/P1 缺陷，`REPORT.md:304, 449`）；修复后 SE 达 A 档，但用户须注意上述三个行为变化会改变既有输出。`e(rss)` 精确公式仍未归因（`limited_quantile/NOTES.md:271-273`；`REPORT.md:481`）。

---

### frontier halfnormal / exponential（E1）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1184-1191`

```stata
clear
set seed 20261036
set obs 400
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double y = 1 + 0.8*x1 + 0.5*x2 + rnormal() - abs(rnormal())
frontier y x1 x2
frontier y x1 x2, distribution(exponential)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1193-1253`

```text
Number of observations (_N) was 0, now 400.

Iteration 0:  Log likelihood = -616.60094  
Iteration 1:  Log likelihood =  -616.5973  
Iteration 2:  Log likelihood = -616.59514  
Iteration 3:  Log likelihood = -616.59382  
Iteration 4:  Log likelihood = -616.59374  
Iteration 5:  Log likelihood = -616.59374  

Stoc. frontier normal/half-normal model                 Number of obs =    400
                                                        Wald chi2(2)  = 246.76
Log likelihood = -616.59374                             Prob > chi2   = 0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7799653   .0553209    14.10   0.000     .6715383    .8883923
          x2 |    .378398   .0561816     6.74   0.000      .268284     .488512
       _cons |   .5780808   1.354648     0.43   0.670     -2.07698    3.233142
-------------+----------------------------------------------------------------
    /lnsig2v |   .2032806   .3876294     0.52   0.600     -.556459    .9630203
    /lnsig2u |   -1.93749   8.937032    -0.22   0.828    -19.45375    15.57877
-------------+----------------------------------------------------------------
     sigma_v |   1.106985     .21455                       .757123    1.618517
     sigma_u |   .3795591   1.696066                      .0000597    2414.832
      sigma2 |   1.369481   .8261411                     -.2497254    2.988688
      lambda |   .3428764   1.907134                     -3.395038     4.08079
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 0.01               Prob >= chibar2 = 0.466

Iteration 0:  Log likelihood = -616.65573  
Iteration 1:  Log likelihood = -616.62442  
Iteration 2:  Log likelihood =  -616.6061  (not concave)
Iteration 3:  Log likelihood = -616.60092  
Iteration 4:  Log likelihood = -616.59847  
Iteration 5:  Log likelihood = -616.59783  
Iteration 6:  Log likelihood = -616.59736  
Iteration 7:  Log likelihood = -616.59724  
Iteration 8:  Log likelihood = -616.59716  
Iteration 9:  Log likelihood = -616.59714  

Stoc. frontier normal/exponential model                 Number of obs =    400
                                                        Wald chi2(2)  = 247.84
Log likelihood = -616.59714                             Prob > chi2   = 0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7802999   .0550908    14.16   0.000     .6723239    .8882758
          x2 |   .3782747   .0561463     6.74   0.000     .2682301    .4883194
       _cons |   .3550751   1.016704     0.35   0.727     -1.637628    2.347778
-------------+----------------------------------------------------------------
    /lnsig2v |   .2401177   .1458387     1.65   0.100     -.0457209    .5259564
    /lnsig2u |  -5.053272   25.40085    -0.20   0.842     -54.83803    44.73149
-------------+----------------------------------------------------------------
     sigma_v |   1.127563   .0822212                       .9773989    1.300798
     sigma_u |   .0799274   1.015113                      1.24e-12    5.17e+09
      sigma2 |   1.277787   .0903572                       1.10069    1.454884
      lambda |   .0708851   1.087649                     -2.060867    2.202638
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 4.6e-04            Prob >= chibar2 = 0.491
```

**westata 结果 / 差距（逐命令）**

- **halfnormal**：证据等级 `E1`，tolerance `1e-4`（`registry.yml:613-616`）；`# retest: worst tier D over 1 row(s); example 'frontier halfnormal' param_rel 0.0010765871449960062 se_rel 0.002527171322009485`（`registry.yml:615`）。修复前系数 1.08e-03 (D)、SE 4.03e-03 (D)（`limited_quantile/NOTES.md:31, 164-168`）；参考对比（另一样本）Stata `x1 .7813064, x2 .517943, _cons 1.047813`（`registry.yml:619`）。
- 修复后（`FIX_REPORT.md:47`）：T8 Hessian 步长修正 → Hessian **1.7e-7 (A)**，但**出厂 SE 仍 2.5e-5 (C)**；`FIX_REPORT.md:72-74` 给出硬证据：同一 Hessian 在 Stata 参数点上给 9.7e-7，在 westata 最优点上给 2.5e-5，且 `ll(westata)` 比 Stata 高 2.1e-10、Stata 梯度范数是 westata 的 44 倍 → 残差来自**停机点**（上轮归因「Hessian 步长」已被替换，`FIX_REPORT.md:89`）。
- **lambda SE 不报告**：delta 方法给 0.388 vs Stata `.0478678`，8 倍差，宁缺勿错（`registry.yml:694-710`，尤其 `:707-709`）。早期还漏掉 `/lnsig2v`、`/lnsig2u` 两行及 Wald chi2(4462.60)、边界 LR `chibar2(01)=23.60`，现已精确（`registry.yml:703-706`）。
- **exponential**：westata 抛 `UnsupportedError`（`frontier: distribution='exponential' is not implemented; only 'halfnormal' is.`），**能力缺口**，非数值错（`limited_quantile/NOTES.md:32, 180-184`；`FIX_REPORT.md:138`；`registry.yml:622` 明言 only halfnormal in scope）。

**根因**：halfnormal SE 先受数值 Hessian 步长（1e-5 太小）影响，修好后残差来自停机点（似然在 `sigma_u→0` 附近极平坦）；exponential 分布未实现。

**证据等级 / 可引用性**：**E1**（`registry.yml:614`）。halfnormal 系数修复后可引用（A），SE 仅 2.5e-5（C），**lambda SE 不可引用（westata 不提供）**；exponential 完全不可复现，必须改用 Stata。

---

### qreg / sqreg / bsqreg（bootstrap VCE）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1260-1264`

```stata
clear
sysuse auto, clear
qreg price weight length, quantile(.5)
sqreg price weight length, quantile(.25 .5) reps(50)
bsqreg price weight length, quantile(.5) reps(50)
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1266-1326`

```text
(1978 automobile data)

Iteration 1:  WLS sum of weighted deviations =  68718.335

Iteration 1:  Sum of abs. weighted deviations =  68667.813
Iteration 2:  Sum of abs. weighted deviations =  65020.851
Iteration 3:  Sum of abs. weighted deviations =  64821.798
Iteration 4:  Sum of abs. weighted deviations =  64709.313
Iteration 5:  Sum of abs. weighted deviations =  64652.295
Iteration 6:  Sum of abs. weighted deviations =  64648.098

Median regression                                   Number of obs =         74
  Raw sum of deviations  71102.5 (about 4934)
  Min sum of deviations  64648.1                    Pseudo R2     =     0.0908

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   1.231139   1.535296     0.80   0.425    -1.830154    4.292432
      length |  -8.129978    53.5886    -0.15   0.880    -114.9826    98.72266
       _cons |     2982.6   5893.314     0.51   0.614    -8768.335    14733.53
------------------------------------------------------------------------------
(fitting base model)

Bootstrap replications (50): .........10.........20.........30.........40......
> ...50 done

Simultaneous quantile regression                    Number of obs =         74
  bootstrap(50) SEs                                 .25 Pseudo R2 =     0.0692
                                                    .50 Pseudo R2 =     0.0908

------------------------------------------------------------------------------
             |              Bootstrap
       price | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
q25          |
      weight |   .8000961    .766094     1.04   0.300    -.7274519    2.327644
      length |  -2.105027   23.00453    -0.09   0.927    -47.97477    43.76471
       _cons |   2396.541   2230.618     1.07   0.286    -2051.184    6844.267
-------------+----------------------------------------------------------------
q50          |
      weight |   1.231139   3.297213     0.37   0.710    -5.343317    7.805596
      length |  -8.129978   97.69888    -0.08   0.934     -202.936    186.6761
       _cons |     2982.6   8945.518     0.33   0.740    -14854.26    20819.46
------------------------------------------------------------------------------
(fitting base model)

Bootstrap replications (50): .........10.........20.........30.........40......
> ...50 done

Median regression, bootstrap(50) SEs                Number of obs =         74
  Raw sum of deviations  71102.5 (about 4934)
  Min sum of deviations  64648.1                    Pseudo R2     =     0.0908

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   1.231139   3.411923     0.36   0.719    -5.572043    8.034321
      length |  -8.129978   100.0922    -0.08   0.935    -207.7081    191.4482
       _cons |     2982.6   9022.944     0.33   0.742    -15008.64    20973.84
------------------------------------------------------------------------------
```

**westata 结果 / 差距（逐命令）**

- **qreg**：证据等级 `E3`，tolerance `1e-3`（`registry.yml:353-356`）；`# retest: exact to 3.1e-15 after the LP polish; every standard error at 8.8e-16 or better`（`registry.yml:355`）。独立复测系数 4.56e-09（τ=.5）/5.68e-07（τ=.25）、SE 5.15e-09 / 4.22e-09（B）（`limited_quantile/NOTES.md:14-15, 33-35, 186-194`）。默认稀疏度估计用 Stata 的 `fitted` 法（Hall-Sheather 带宽），核密度法会差 29%（`.0457925 vs .0355009`）（`registry.yml:364`）。
- **qreg, vce(robust)**：证据等级 `E3`（`registry.yml:367-369`）；τ=.5 两边 Ψ²≡0.25 无法区分 meat，一致 5.8e-9；**τ≠.5 修复前是真 bug (E)**：τ=.25 稳健 SE 高 3.5%–4.6%（`limited_quantile/NOTES.md:36, 198-208`），异方差 DGP 最高偏高 **128%**（`REPORT.md:169, 390`）。修复后 T4 → **1.5e-8（6 组全过，A）**（`FIX_REPORT.md:43`）；正确公式为 **meat `τ(1−τ)X'X` 且 bread 保留逐点密度 `f_i`**，两者缺一不可（`FIX_REPORT.md:87`）。
- **sqreg / bsqreg**：bsqreg 证据等级 `E1`，tolerance `2.0e-2`（`registry.yml:391-394`）；`# retest: worst tier E over 1 row(s); example 'bsqreg median pooled 4x500' param_rel 4.564162312491247e-09 se_rel 0.021891364165441938`（`registry.yml:393`）。系数与 qreg 同（B，4.56e-9/5.68e-7），但 bootstrap SE 未修复：4×500 池化后 Stata bsqreg SE `0.102453 / 0.088847 / 0.084768` vs westata `0.102590 / 0.087713 / 0.082913`，相对差 **0.13% / 1.3% / 2.2%**（`limited_quantile/NOTES.md:37-38, 212-221`）；sqreg 池化 SE 差 **3.35e-02 (E)**（`limited_quantile/NOTES.md:18`）。`bsqreg/robust` 比值两边形状不同（Stata `1.199/1.224/1.051` vs westata `1.034/1.248/1.304`），说明**重抽样方案差异**而非舍入（`limited_quantile/NOTES.md:229-238`）。`FIX_REPORT.md` 的 24 项修复表中**没有 sqreg/bsqreg 条目**，且 `REPORT.md:472`、`FIX_REPORT.md:93-95` 明确其未被独立复算/措辞需谨慎。
- 上面证据脚本用 `reps(50)`；复测用 `reps(500)` × 4 seed 池化以降低 MC 噪声，两套数字不可混比。Stata 不接受 `sqreg, seed()`（`option seed() not allowed, r(198)`），只能 `set seed`（`limited_quantile/NOTES.md:239-240`）。

**根因**：bootstrap VCE 依赖重抽样流与方案。Stata 的 MT19937-64 已实现（bootstrap 可逐位复现，`registry.yml:802`），但 sqreg/bsqreg 的「是否按行/同一 draw 拟各分位/偏差修正」未公开，池化后仍差 2–3%（`limited_quantile/NOTES.md:232-238`）。

**证据等级 / 可引用性**：qreg 系数与 SE **E3 可引用**；修复后 `vce(robust)` 全 τ 可引用（A）。**sqreg/bsqreg 的 bootstrap SE 不可引用**（E 档、未修复、未独立复算）；其系数可引用（B，与 qreg 相同）。

---

### heckman twostep / etregress twostep（E1；ML 不支持）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1333-1342`

```stata
clear
set seed 20261037
set obs 500
gen double z1 = rnormal()
gen double z2 = rnormal()
gen double s = 0.5*z1 + 0.5*z2 + rnormal()
gen byte sel = (s > 0)
gen double y = 1 + 0.8*z1 + rnormal() if sel
heckman y z1, select(sel = z1 z2) twostep
etregress y z1, treat(sel = z1 z2) twostep
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1344-1372`

```text
Number of observations (_N) was 0, now 500.
(242 missing values generated)

Heckman selection model -- two-step estimates   Number of obs     =        500
(regression model with sample selection)              Selected    =        258
                                                       Nonselected =        242

                                                Wald chi2(1)      =      68.74
                                                Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y            |
          z1 |   .7059436   .0851437     8.29   0.000     .5390651    .8728222
       _cons |   1.393402   .1971778     7.07   0.000     1.006941    1.779863
-------------+----------------------------------------------------------------
sel          |
          z1 |   .3566203   .0617786     5.77   0.000     .2355364    .4777041
          z2 |   .5379834    .067637     7.95   0.000     .4054174    .6705495
       _cons |  -.0121444   .0602667    -0.20   0.840     -.130265    .1059762
-------------+----------------------------------------------------------------
/mills       |
      lambda |   -.565823   .2593783    -2.18   0.029    -1.074195    -.057451
-------------+----------------------------------------------------------------
         rho |   -0.47315
       sigma |  1.1958748
------------------------------------------------------------------------------
treatments do not vary
```

> 注意：证据脚本中 `etregress y z1, treat(sel = z1 z2) twostep` 在同一数据上只打印了 `treatments do not vary`，**没有产生 etregress 系数表**。因此 etregress 的可比数字只能取 registry/复测记录（见下），不可从此输出块编造。

**westata 结果 / 差距（逐命令）**

- **heckman twostep**：证据等级 `E1`，tolerance `5.0e-2`（`registry.yml:278-281`）；`# retest: after the corrected-VCE fix, se_rel 1.88e-05 (was 6.81e-02)`（`registry.yml:280`）；`retest_gap … E3 → E1; worst tier E, 1 rows`（`registry.yml:289`）。回归系数差 1.3e-9（λ 系数 `0.5301503851 vs 0.5301503857` 一致）；修复前 SE 6.81e-02 (E)（`limited_quantile/NOTES.md:27, 104-106`）。派生量错：`e(sigma)` westata `sqrt(RSS/(m−3))=0.904786` vs Stata `0.970088`（差 6.7%），Stata 公式为 `sqrt(RSS/m + b_λ²·mean(λ(λ+w)))`，复现到 1.8e-10；`e(rho)` 0.58594 vs 0.54650（差 7.2%）（`limited_quantile/NOTES.md:109-119`）。选择方程块 westata 用联合 sandwich 使 `select:z1` SE 高 6.8%（0.076046 vs 0.071195）；结果方程块高 1.7%–3.1%，Greene 修正的多种变体均无法复现（`limited_quantile/NOTES.md:122-133`）。修复后 T5 → `e(sigma)` **1.8e-10**、`e(rho)` **9.6e-10 (A)**（`FIX_REPORT.md:44`）。
- **etregress twostep**：证据等级 `E3`（`registry.yml:291-294`），但注意 registry 的 `# retest: after the corrected-VCE fix, coefficients 3.8e-11 and standard errors 2.2e-11 (re-measured 2026-10-24)`（`registry.yml:293`）与 `retest_gap … E3 → E1; worst tier E, 1 rows`（`registry.yml:301`）矛盾——后者是修复前基线（`REPORT.md:160`：「系数 A 档 3.84e-11，但 SE 在 E 档 6.77e-2」；`limited_quantile/NOTES.md:29, 147-161`）。修复前 **`e(rho)` 符号错**：本 DGP Stata `+0.42835` vs westata `−0.44860`，另一 DGP `−0.57154` vs `+0.62258`，两次互为相反数；因 westata 用 `rho = −b_ctrl/σ`，而 Stata `e(lambda)=b_ctrl=ρσ`，正确为 `rho = +b_ctrl/σ`。`e(sigma)` 3–4% 偏差；`e(sigma1)/e(sigma2)` Stata 19.5 根本不存（`limited_quantile/NOTES.md:150-158`）。修复后 T6 → **8.0e-12 (A)**（`FIX_REPORT.md:45`）。
- **`heckman, ml` / `etregress, ml`**：两者均 `UnsupportedError`（`limited_quantile/NOTES.md:28-29, 135-145`；`FIX_REPORT.md:136-137`）。**关键警告**：Stata 的 `etregress` 默认就是 ML，westata 唯一可用的是 control-function/two-step，**不是 Stata 默认**（`registry.yml:300`；`REPORT.md:175-177`）。

**根因**：two-step 的派生量定义错（`e(sigma)`/`e(rho)`）与联合 sandwich bread 不同于 Stata 的 corrected VCE；etregress 的 rho 多一个负号。ML 路径未实现属能力缺口。

**证据等级 / 可引用性**：heckman **E1**、etregress 系数 **E3**；修复后系数与 SE 可引用（A）。**ML 结果不可复现**；调用 westata `etregress` 而不显式指定 `twostep` 语义会与 Stata 默认不同，必须写明。

---

### permute（E1，shuffle order 不可复现）

**Stata 脚本（含取数）** — `evidence/stata_complete_output.txt:1437-1442`

```stata
clear
set seed 20261039
set obs 200
gen double x = rnormal()
gen double y = 0.2*x + rnormal()
permute y _b[x], reps(100) nodots: regress y x
```

**Stata 完整输出（StataNow 19.5 MP 实测）** — `evidence/stata_complete_output.txt:1444-1463`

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

**westata 结果 / 差距**

- 证据等级 `E1`，tolerance `5.0e-1`（`registry.yml:804-807`）；`# retest: worst tier E over 3 row(s); example 'permute: Monte Carlo p-value across 6 seeds (weak effect, 400 reps)' param_rel 0.012076059850373966`（`registry.yml:806`）；`retest_gap … E2 → E1; worst tier E, 3 rows`（`registry.yml:816`）。
- 观测统计量 `_b[x]`：**A 档 2.80e-15**（`systems_causal/NOTES.md:74, 340`）。注意 Stata 的 `r(b)` 是 float32（`1.746559143066406` vs `e(b)` 的 `1.7465591583457587`，相对差 8.75e-09），必须用 `e(b)` 比（`systems_causal/NOTES.md:341-343`；`NOTES.md:492`）。
- 同种子 p 值**不可逐次复现**：Stata 200 次上侧 0 命中 → 双侧 p=0.0000；westata 用 `(c+1)/(reps+1)` 下限 1/201=0.004975；绝对差 **4.98e-03**（恰 1 个 MC 网格），记 D 档（`systems_causal/NOTES.md:75, 344-349`）。
- 分布层面（弱效应 `y=0.05x+noise`, n=80, 6 seed × 400 reps）：Stata p `[0.880, 0.825, 0.810, 0.790, 0.845, 0.795]` 均值 **0.8242**；westata `[0.8254, 0.7880, 0.8229, 0.8978, 0.8130, 0.8703]` 均值 **0.8362**，差 **1.21e-02**，小于单均值 MC 标准误（~0.04）（`systems_causal/NOTES.md:76, 350-361`）。这只是量级检查，不宣称分布完全一致。
- 生成器已修正为 MT19937-64 并对照 Stata 文档参考值验证；但**shuffle order** 由 Stata 内部例程决定、调用序列未公开（`registry.yml:815`）。`bootstrap` 在同时期升到 E3 正因为其 shuffle 顺序有 `bsampl_w.ado` 可读（`registry.yml:815`；`registry.yml:802`）。
- 接口缺口：westata `Permute` 只支持 `permute=<回归自变量>`，不支持 Stata 通用 `permute <varlist> <exp_list>`（如 `_b[x]`、`r(F)` 表达式）（`systems_causal/NOTES.md:363-364, 473-474`）。

**根因**：Stata 的置换调用序列未公开；同一 seed 下 westata 的 Fisher-Yates + MT19937-64 产生不同置换序列。p 值依赖置换统计量的经验分布，故统计含义一致且生成器正确，但逐格比较不可能（`registry.yml:815`）。此外 `(c+1)/(reps+1)` 规则使 p 系统性偏大 ~1/(reps+1)（`systems_causal/NOTES.md:359-360`）。

**证据等级 / 可引用性**：**E1(a)**（`registry.yml:805`）。**p 值不可逐次引用，也不可与 Stata 单元格对齐**；仅可作分布层面的量级参考。观测统计量可引用（A）。`REPORT.md:470` 与 `:468` 明确：bootstrap 同种子可逐位复现，permute 不能。

---

## 汇总：可引用性一览

| 命令 | registry 等级 | 修复前最差相对差（系数 / SE） | 修复后 | SE / z / p 是否可引用 |
|---|---|---|---|---|
| `arima, arima(1,0,0)` | E1 | 2.735e-03 (D) / 6.678e-05 (C) | `e(N)` 修复；系数停机点残差保留 | 部分：z/p 不翻转，约 4 位有效数字 |
| `arch, arch(1) garch(1)` | E2 | 1.068e-02 (E) / 2.782e-01 (E) | B：1.8e-4 / 1.5e-4 | **修复前不可引用**；修复后谨慎 |
| `pperron` | E2 | 带宽差 → 1.6e-2 | 套用 NW 规则后 A（2e-13） | 可引用；`kpss` 第三方不可引用 |
| `var` / `varsoc` | E2 | SE 5.1e-3 / `e(Sigma)` 1.7e-2 (E) | V1/V2 → A | 修复后可引用；原始 `select_order` 数值不可直接引用 |
| `tobit` | E2 | 1e-8 / **5.43e-02**（`/sigma` SE） | T1/T2 → A | **修复前 `/sigma` SE/z 不可引用**；修复后可 |
| `truncreg` / `intreg` | E2 / E2 | 1e-7~1.6e-6 / 2e-6~8e-5 (C) | 未列入修复清单 | 可引用到约 4 位有效数字 |
| `rreg` | E1 | ~2e-3 / **2.06e-01 (E)** | T7 → 2.7e-11 (A)，但 3 项行为变化 | **修复前不可引用**；修复后可（注意行为变化） |
| `frontier` halfnormal | E1 | 1.08e-03 / 4.03e-03 (D) | Hessian A；出厂 SE 2.5e-5 (C) | 系数可；SE 有限；**lambda SE 不提供** |
| `frontier` exponential | E1 | `UnsupportedError` | 未实现 | **不可复现** |
| `qreg` | E3 | 4.6e-9 / 5.2e-9 (B) | 精确 | 可引用 |
| `qreg, vce(robust)` τ≠.5 | E3 | 4.6e-2（异方差最高 1.28） | T4 → 1.5e-8 (A) | **修复前不可引用**；修复后可 |
| `sqreg` / `bsqreg` | E1（bsqreg） | 5.7e-7 / **3.35e-02, 2.19e-02 (E)** | **未修复** | **bootstrap SE 不可引用**；系数可 |
| `heckman twostep` | E1 | 1.3e-9 / **6.81e-02 (E)** | T5 → 1.8e-10 / 9.6e-10 (A) | 修复后可；ML 不支持 |
| `etregress twostep` | E3 | 3.8e-11 / **6.77e-02 (E)**，rho 反号 | T6 → 8.0e-12 (A) | 修复后可；**默认 ML 不可复现** |
| `permute` | E1 | 统计量 A；p 绝对差 4.98e-03 (D) shuffle 未复现 | 未修（不可修） | **p 不可逐次引用**；统计量可 |

**最后提醒（来自 `REPORT.md:464-466`）**：`arima`/`arch` 有两行同名 `_cons`，`var`/`vec` 按方程重名，`intreg`/`frontier` 有多个 `_cons`——任何按名字对齐的比对都会取错行，必须按显式声明配对或打印行序重命名。上述所有 Stata 输出块均为原文逐字复制，未做任何截断或数字重算。
