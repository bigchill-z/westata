# linear_iv（工具变量）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

`make_panel()`：seed=20261024，14 组×10 期，`x1,x2,z1,z2~N(0,1)`，固定效应 `fe_g~N(0,0.5)`、`fe_t~N(0,0.3)`；`e1=0.8z1+0.3z2+N(0,1)+0.5N(0,1)`；`yiv=1+2x1-0.4e1+N(0,0.7)`。以下 5 条都是 sweep 的 ALTERNATIVE 诊断行，比较westata与 Stata 的映射口径，不是数值缺陷。

## 逐条命令、差异与真实输出

### 7c areg absorb(gid) vce(cluster gid) vs FEOLS [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.86e-02**

Stata 命令：`areg y x1 x2, absorb(gid) vce(cluster gid)`

```text

Linear regression, absorbing indicators             Number of obs     =    140
Absorbed variable: gid                              No. of categories =     14
                                                    F(2, 13)          = 672.30
                                                    Prob > F          = 0.0000
                                                    R-squared         = 0.8741
                                                    Adj R-squared     = 0.8588
                                                    Root MSE          = 0.7826

                                   (Std. err. adjusted for 14 clusters in gid)
------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.956993   .0551253    35.50   0.000     1.837902    2.076084
          x2 |  -.7103637   .0808537    -8.79   0.000    -.8850374   -.5356899
       _cons |   1.037503   .0081241   127.71   0.000     1.019952    1.055054
------------------------------------------------------------------------------
```

Stata 命令：`reghdfe y x1 x2, absorb(gid) vce(cluster gid)`

```text
(MWFE estimator converged in 1 iterations)

HDFE Linear regression                            Number of obs   =        140
Absorbing 1 HDFE group                            F(   2,     13) =     742.78
Statistics robust to heteroskedasticity           Prob > F        =     0.0000
                                                  R-squared       =     0.8741
                                                  Adj R-squared   =     0.8588
                                                  Within R-sq.    =     0.8529
Number of clusters (gid)     =         14         Root MSE        =     0.7826

                                   (Std. err. adjusted for 14 clusters in gid)
------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.956993   .0524447    37.32   0.000     1.843693    2.070293
          x2 |  -.7103637    .076922    -9.23   0.000    -.8765434   -.5441839
       _cons |   1.037503    .007729   134.24   0.000     1.020805      1.0542
------------------------------------------------------------------------------

Absorbed degrees of freedom:
-----------------------------------------------------+
 Absorbed FE | Categories  - Redundant  = Num. Coefs |
-------------+---------------------------------------|
         gid |        14          14           0    *|
-----------------------------------------------------+
* = FE nested within cluster; treated as redundant for DoF computation
```

### 11f ivregress liml vce(cluster gid) small vs westata cluster [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.33e-02**

Stata 命令：`ivregress liml yiv x1 (e1 = z1 z2), vce(cluster gid) small`

```text

Instrumental-variables LIML regression            Number of obs   =        140
                                                  F(  2,    13)   =     767.48
                                                  Prob > F        =     0.0000
                                                  R-squared       =     0.9095
                                                  Adj R-squared   =     0.9082
                                                  Root MSE        =     .68993

                                   (Std. err. adjusted for 14 clusters in gid)
------------------------------------------------------------------------------
             |               Robust
         yiv | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          e1 |  -.5023699   .0959338    -5.24   0.000    -.7096223   -.2951175
          x1 |   2.091811   .0533951    39.18   0.000     1.976458    2.207164
       _cons |   1.007465   .0693753    14.52   0.000     .8575891    1.157341
------------------------------------------------------------------------------
Endogenous: e1
Exogenous:  x1 z1 z2
```

### 10d ivregress 2sls vce(robust) vs westata HC1 [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.09e-02**

Stata 命令：`ivregress 2sls yiv x1 (e1 = z1 z2), vce(robust)`

```text

Instrumental-variables 2SLS regression            Number of obs   =        140
                                                  Wald chi2(2)    =    1346.09
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.9095
                                                  Root MSE        =      .6825

------------------------------------------------------------------------------
             |               Robust
         yiv | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          e1 |  -.5023826   .0800381    -6.28   0.000    -.6592543   -.3455109
          x1 |   2.091809   .0601193    34.79   0.000     1.973977    2.209641
       _cons |   1.007465   .0568439    17.72   0.000     .8960531    1.118877
------------------------------------------------------------------------------
Endogenous: e1
Exogenous:  x1 z1 z2
```

### 12c ivregress gmm vce(robust) vs westata HC1 [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.09e-02**

Stata 命令：`ivregress gmm yiv x1 (e1 = z1 z2), vce(robust)`

```text

Instrumental-variables GMM regression             Number of obs   =        140
                                                  Wald chi2(2)    =    1373.37
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.9095
GMM weight matrix: Robust                         Root MSE        =     .68251

------------------------------------------------------------------------------
             |               Robust
         yiv | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          e1 |  -.5027537   .0800473    -6.28   0.000    -.6596436   -.3458638
          x1 |   2.095048   .0596044    35.15   0.000     1.978225     2.21187
       _cons |   1.008667   .0567706    17.77   0.000     .8973991    1.119936
------------------------------------------------------------------------------
Endogenous: e1
Exogenous:  x1 z1 z2
```

### 11d ivregress liml vce(robust) vs westata HC1 [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.09e-02**

Stata 命令：`ivregress liml yiv x1 (e1 = z1 z2), vce(robust)`

```text

Instrumental-variables LIML regression            Number of obs   =        140
                                                  Wald chi2(2)    =    1345.91
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.9095
                                                  Root MSE        =      .6825

------------------------------------------------------------------------------
             |               Robust
         yiv | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          e1 |  -.5023699   .0803036    -6.26   0.000    -.6597622   -.3449777
          x1 |   2.091811   .0601252    34.79   0.000     1.973968    2.209654
       _cons |   1.007465   .0568438    17.72   0.000     .8960535    1.118877
------------------------------------------------------------------------------
Endogenous: e1
Exogenous:  x1 z1 z2
```
