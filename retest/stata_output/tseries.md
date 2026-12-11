# tseries（时间序列）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

共享 `rng=default_rng(20261024)`，顺序生成 `y_ar`(AR(1),φ=0.6)、`y_rw`(随机游走+MA(1)θ=0.5)、`y_111`(差分 ARMA(1,1))、`y_s`(季节 MA(1)@4)、`y1/y2`(VAR(1))，`yc1/yc2`(seed=1 协整对)、`yb1/yb2`(seed=248 边界协整对)，N=300；`yg`(seed=777 GARCH(1,1)) 单独 600 obs。主数据 `tsset t`，ARCH 用 VOL `tsset t`。

## 逐条命令、差异与真实输出

### arch: GARCH(1,1) no longer inherits robust [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.85e-01**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行；底层是 VOL 上的 GARCH。

Stata 命令：`arch yg, arch(1) garch(1)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -837.78612  
Iteration 1:  Log likelihood = -829.80353  
Iteration 2:  Log likelihood = -825.45183  
Iteration 3:  Log likelihood = -824.47558  
Iteration 4:  Log likelihood = -824.38072  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -824.37843  
Iteration 6:  Log likelihood = -824.37793  
Iteration 7:  Log likelihood = -824.37793  

ARCH family regression

Sample: 1 thru 600                              Number of obs     =        600
                                                Wald chi2(.)      =          .
Log likelihood = -824.3779                      Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
          yg | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yg           |
       _cons |  -.0385593   .0374033    -1.03   0.303    -.1118683    .0347498
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .1021076   .0372587     2.74   0.006     .0290819    .1751333
             |
       garch |
         L1. |   .8383573   .0576102    14.55   0.000     .7254435    .9512712
             |
       _cons |   .0581858    .032649     1.78   0.075     -.005805    .1221766
------------------------------------------------------------------------------
```

### var: Granger causality, VAR(2) internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.71e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行；内部自由度换算。

Stata 命令：`var y1 y2, lags(1/2)`

```text

Vector autoregression

Sample: 3 thru 300                              Number of obs     =        298
Log likelihood =  -834.5377                     AIC               =   5.668038
FPE            =   .9923198                     HQIC              =   5.717699
Det(Sigma_ml)  =    .927901                     SBIC              =   5.792102

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    5     .997801   0.3056   131.1742   0.0000
y2                    5     .981881   0.2685   109.3865   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .4716686   .0575467     8.20   0.000     .3588791    .5844582
         L2. |   .0559258   .0600594     0.93   0.352    -.0617885    .1736401
             |
          y2 |
         L1. |    .204514    .058887     3.47   0.001     .0890976    .3199303
         L2. |   .1121806   .0566945     1.98   0.048     .0010614    .2232998
             |
       _cons |   .0012488   .0574969     0.02   0.983     -.111443    .1139406
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |   -.325788   .0566286    -5.75   0.000    -.4367779    -.214798
         L2. |   .0330257   .0591012     0.56   0.576    -.0828105    .1488619
             |
          y2 |
         L1. |   .3924353   .0579474     6.77   0.000     .2788605    .5060102
         L2. |   -.050168   .0557899    -0.90   0.369    -.1595142    .0591783
             |
       _cons |  -.0418463   .0565795    -0.74   0.460    -.1527401    .0690475
------------------------------------------------------------------------------
```

Stata 命令：`vargranger`

```text

   Granger causality Wald tests
  +------------------------------------------------------------------+
  |          Equation           Excluded |   chi2     df Prob > chi2 |
  |--------------------------------------+---------------------------|
  |                y1                 y2 |  24.579     2    0.000    |
  |                y1                ALL |  24.579     2    0.000    |
  |--------------------------------------+---------------------------|
  |                y2                 y1 |  40.034     2    0.000    |
  |                y2                ALL |  40.034     2    0.000    |
  +------------------------------------------------------------------+
```

### var: VAR(2) e(Sigma) internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.68e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行。

Stata 命令：`var y1 y2, lags(1/2)`

```text

Vector autoregression

Sample: 3 thru 300                              Number of obs     =        298
Log likelihood =  -834.5377                     AIC               =   5.668038
FPE            =   .9923198                     HQIC              =   5.717699
Det(Sigma_ml)  =    .927901                     SBIC              =   5.792102

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    5     .997801   0.3056   131.1742   0.0000
y2                    5     .981881   0.2685   109.3865   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .4716686   .0575467     8.20   0.000     .3588791    .5844582
         L2. |   .0559258   .0600594     0.93   0.352    -.0617885    .1736401
             |
          y2 |
         L1. |    .204514    .058887     3.47   0.001     .0890976    .3199303
         L2. |   .1121806   .0566945     1.98   0.048     .0010614    .2232998
             |
       _cons |   .0012488   .0574969     0.02   0.983     -.111443    .1139406
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |   -.325788   .0566286    -5.75   0.000    -.4367779    -.214798
         L2. |   .0330257   .0591012     0.56   0.576    -.0828105    .1488619
             |
          y2 |
         L1. |   .3924353   .0579474     6.77   0.000     .2788605    .5060102
         L2. |   -.050168   .0557899    -0.90   0.369    -.1595142    .0591783
             |
       _cons |  -.0418463   .0565795    -0.74   0.460    -.1527401    .0690475
------------------------------------------------------------------------------
```

### var: Granger causality, VAR(1) internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.01e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行。

Stata 命令：`var y1 y2, lags(1)`

```text

Vector autoregression

Sample: 2 thru 300                              Number of obs     =        299
Log likelihood =  -839.3051                     AIC               =   5.654214
FPE            =    .978692                     HQIC              =   5.683935
Det(Sigma_ml)  =   .9401899                     SBIC              =   5.728471

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    3     1.00056   0.2957   125.5419   0.0000
y2                    3     .978943   0.2657   108.2115   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .5209047   .0489213    10.65   0.000     .4250208    .6167887
             |
          y2 |
         L1. |   .2335801   .0511054     4.57   0.000     .1334153    .3337448
             |
       _cons |  -.0056862   .0576953    -0.10   0.921    -.1187668    .1073945
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |  -.3207366   .0478644    -6.70   0.000     -.414549   -.2269241
             |
          y2 |
         L1. |   .3610559   .0500013     7.22   0.000     .2630552    .4590567
             |
       _cons |  -.0419964   .0564488    -0.74   0.457    -.1526341    .0686413
------------------------------------------------------------------------------
```

Stata 命令：`vargranger`

```text

   Granger causality Wald tests
  +------------------------------------------------------------------+
  |          Equation           Excluded |   chi2     df Prob > chi2 |
  |--------------------------------------+---------------------------|
  |                y1                 y2 |   20.89     1    0.000    |
  |                y1                ALL |   20.89     1    0.000    |
  |--------------------------------------+---------------------------|
  |                y2                 y1 |  44.903     1    0.000    |
  |                y2                ALL |  44.903     1    0.000    |
  +------------------------------------------------------------------+
```

### var: VAR(1) e(Sigma) internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.00e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行。

Stata 命令：`var y1 y2, lags(1)`

```text

Vector autoregression

Sample: 2 thru 300                              Number of obs     =        299
Log likelihood =  -839.3051                     AIC               =   5.654214
FPE            =    .978692                     HQIC              =   5.683935
Det(Sigma_ml)  =   .9401899                     SBIC              =   5.728471

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    3     1.00056   0.2957   125.5419   0.0000
y2                    3     .978943   0.2657   108.2115   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .5209047   .0489213    10.65   0.000     .4250208    .6167887
             |
          y2 |
         L1. |   .2335801   .0511054     4.57   0.000     .1334153    .3337448
             |
       _cons |  -.0056862   .0576953    -0.10   0.921    -.1187668    .1073945
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |  -.3207366   .0478644    -6.70   0.000     -.414549   -.2269241
             |
          y2 |
         L1. |   .3610559   .0500013     7.22   0.000     .2630552    .4590567
             |
       _cons |  -.0419964   .0564488    -0.74   0.457    -.1526341    .0686413
------------------------------------------------------------------------------
```

### var: VAR(2) standard errors internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.42e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行。

Stata 命令：`var y1 y2, lags(1/2)`

```text

Vector autoregression

Sample: 3 thru 300                              Number of obs     =        298
Log likelihood =  -834.5377                     AIC               =   5.668038
FPE            =   .9923198                     HQIC              =   5.717699
Det(Sigma_ml)  =    .927901                     SBIC              =   5.792102

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    5     .997801   0.3056   131.1742   0.0000
y2                    5     .981881   0.2685   109.3865   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .4716686   .0575467     8.20   0.000     .3588791    .5844582
         L2. |   .0559258   .0600594     0.93   0.352    -.0617885    .1736401
             |
          y2 |
         L1. |    .204514    .058887     3.47   0.001     .0890976    .3199303
         L2. |   .1121806   .0566945     1.98   0.048     .0010614    .2232998
             |
       _cons |   .0012488   .0574969     0.02   0.983     -.111443    .1139406
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |   -.325788   .0566286    -5.75   0.000    -.4367779    -.214798
         L2. |   .0330257   .0591012     0.56   0.576    -.0828105    .1488619
             |
          y2 |
         L1. |   .3924353   .0579474     6.77   0.000     .2788605    .5060102
         L2. |   -.050168   .0557899    -0.90   0.369    -.1595142    .0591783
             |
       _cons |  -.0418463   .0565795    -0.74   0.460    -.1527401    .0690475
------------------------------------------------------------------------------
```

### arima: ARIMA(1,0,0) sarima(0,0,1,4)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.46e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arima y_s, arima(1,0,0) sarima(0,0,1,4)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -449.32723  
Iteration 1:  Log likelihood = -438.05905  
Iteration 2:  Log likelihood = -434.66416  
Iteration 3:  Log likelihood = -434.39277  
Iteration 4:  Log likelihood = -434.29504  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -433.99216  
Iteration 6:  Log likelihood = -433.98847  
Iteration 7:  Log likelihood = -433.98843  

ARIMA regression

Sample: 1 thru 300                              Number of obs     =        300
                                                Wald chi2(2)      =     107.75
Log likelihood = -433.9884                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
         y_s | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_s          |
       _cons |  -.0230126   .1623541    -0.14   0.887    -.3412207    .2951956
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |   .5241587   .0553112     9.48   0.000     .4157508    .6325666
-------------+----------------------------------------------------------------
ARMA4        |
          ma |
         L1. |   .2881791   .0654014     4.41   0.000     .1599948    .4163634
-------------+----------------------------------------------------------------
      /sigma |   1.026853   .0430702    23.84   0.000     .9424375    1.111269
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        300          .  -433.9884       4   875.9769    890.792
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### var: VAR(1) standard errors internal DOF [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.03e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行。

Stata 命令：`var y1 y2, lags(1)`

```text

Vector autoregression

Sample: 2 thru 300                              Number of obs     =        299
Log likelihood =  -839.3051                     AIC               =   5.654214
FPE            =    .978692                     HQIC              =   5.683935
Det(Sigma_ml)  =   .9401899                     SBIC              =   5.728471

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
y1                    3     1.00056   0.2957   125.5419   0.0000
y2                    3     .978943   0.2657   108.2115   0.0000
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          y1 |
         L1. |   .5209047   .0489213    10.65   0.000     .4250208    .6167887
             |
          y2 |
         L1. |   .2335801   .0511054     4.57   0.000     .1334153    .3337448
             |
       _cons |  -.0056862   .0576953    -0.10   0.921    -.1187668    .1073945
-------------+----------------------------------------------------------------
y2           |
          y1 |
         L1. |  -.3207366   .0478644    -6.70   0.000     -.414549   -.2269241
             |
          y2 |
         L1. |   .3610559   .0500013     7.22   0.000     .2630552    .4590567
             |
       _cons |  -.0419964   .0564488    -0.74   0.457    -.1526341    .0686413
------------------------------------------------------------------------------
```

### arima: ARIMA(1,0,0) with constant

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.74e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arima y_ar, arima(1,0,0)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -417.89024  
Iteration 1:  Log likelihood = -417.88864  
Iteration 2:  Log likelihood = -417.88863  

ARIMA regression

Sample: 1 thru 300                              Number of obs     =        300
                                                Wald chi2(1)      =     149.72
Log likelihood = -417.8886                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
        y_ar | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_ar         |
       _cons |  -.0070349   .1306149    -0.05   0.957    -.2630354    .2489656
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |   .5680138    .046422    12.24   0.000     .4770284    .6589992
-------------+----------------------------------------------------------------
      /sigma |   .9737453   .0416185    23.40   0.000     .8921745    1.055316
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        300          .  -417.8886       3   841.7773   852.8886
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### arima: ARIMA(1,1,1) with drift

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.39e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arima y_111, arima(1,1,1)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood =  -400.6046  
Iteration 1:  Log likelihood = -400.15097  
Iteration 2:  Log likelihood = -400.14202  
Iteration 3:  Log likelihood = -400.14188  
Iteration 4:  Log likelihood = -400.14187  

ARIMA regression

Sample: 2 thru 300                              Number of obs     =        299
                                                Wald chi2(2)      =     169.86
Log likelihood = -400.1419                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
     D.y_111 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_111        |
       _cons |   .0286231   .1230784     0.23   0.816    -.2126061    .2698522
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |   .4412602   .0749532     5.89   0.000     .2943545    .5881658
             |
          ma |
         L1. |   .2857151   .0802116     3.56   0.000     .1285032     .442927
-------------+----------------------------------------------------------------
      /sigma |   .9216713    .038412    23.99   0.000     .8463853    .9969574
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        299          .  -400.1419       4   808.2837   823.0855
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### arima: ARIMA(0,1,1) with drift

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.35e-04**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arima y_rw, arima(0,1,1)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -440.91706  
Iteration 1:  Log likelihood =  -440.3103  
Iteration 2:  Log likelihood = -440.27591  
Iteration 3:  Log likelihood = -440.27343  
Iteration 4:  Log likelihood = -440.27326  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -440.27325  

ARIMA regression

Sample: 2 thru 300                              Number of obs     =        299
                                                Wald chi2(1)      =      61.12
Log likelihood = -440.2732                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
      D.y_rw | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_rw         |
       _cons |  -.1623359   .0872378    -1.86   0.063    -.3333189    .0086471
-------------+----------------------------------------------------------------
ARMA         |
          ma |
         L1. |   .4240433   .0542417     7.82   0.000     .3177315    .5303551
-------------+----------------------------------------------------------------
      /sigma |   1.054663   .0422979    24.93   0.000     .9717604    1.137565
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        299          .  -440.2732       3   886.5465   897.6478
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### arch: ARCH(1) only

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.43e-04**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arch yg, arch(1)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -839.19751  
Iteration 1:  Log likelihood = -839.03992  
Iteration 2:  Log likelihood = -839.02382  
Iteration 3:  Log likelihood = -839.02379  

ARCH family regression

Sample: 1 thru 600                              Number of obs     =        600
                                                Wald chi2(.)      =          .
Log likelihood = -839.0238                      Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
          yg | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yg           |
       _cons |  -.0457527   .0401382    -1.14   0.254    -.1244222    .0329168
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .0915143   .0491376     1.86   0.063    -.0047936    .1878222
             |
       _cons |    .878115   .0607141    14.46   0.000     .7591174    .9971125
------------------------------------------------------------------------------
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        600          .  -839.0238       3   1684.048   1697.238
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### arch: GARCH(1,1)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.78e-04**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arch yg, arch(1) garch(1)`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -837.78612  
Iteration 1:  Log likelihood = -829.80353  
Iteration 2:  Log likelihood = -825.45183  
Iteration 3:  Log likelihood = -824.47558  
Iteration 4:  Log likelihood = -824.38072  
(switching optimization to BFGS)
Iteration 5:  Log likelihood = -824.37843  
Iteration 6:  Log likelihood = -824.37793  
Iteration 7:  Log likelihood = -824.37793  

ARCH family regression

Sample: 1 thru 600                              Number of obs     =        600
                                                Wald chi2(.)      =          .
Log likelihood = -824.3779                      Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
          yg | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yg           |
       _cons |  -.0385593   .0374033    -1.03   0.303    -.1118683    .0347498
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .1021076   .0372587     2.74   0.006     .0290819    .1751333
             |
       garch |
         L1. |   .8383573   .0576102    14.55   0.000     .7254435    .9512712
             |
       _cons |   .0581858    .032649     1.78   0.075     -.005805    .1221766
------------------------------------------------------------------------------
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        600          .  -824.3779       4   1656.756   1674.344
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### arima: ARIMA(1,0,0) noconstant

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.95e-05**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`arima y_ar, arima(1,0,0) noconstant`

```text

(setting optimization to BHHH)
Iteration 0:  Log likelihood = -417.89132  
Iteration 1:  Log likelihood =  -417.8901  
Iteration 2:  Log likelihood =  -417.8901  

ARIMA regression

Sample: 1 thru 300                              Number of obs     =        300
                                                Wald chi2(1)      =     149.80
Log likelihood = -417.8901                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |                 OPG
        y_ar | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |   .5680119   .0464085    12.24   0.000     .4770529     .658971
-------------+----------------------------------------------------------------
      /sigma |   .9737448   .0414807    23.47   0.000     .8924441    1.055046
------------------------------------------------------------------------------
Note: The test of the variance against zero is one sided, and the two-sided
      confidence interval is truncated at zero.
```

Stata 命令：`estat ic`

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        300          .  -417.8901       2   839.7802   847.1878
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### vecrank: borderline pair, lags(2), trend(constant), max

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.01e-05**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：声明的 r() 不含统计量，唯一证据是打印表。

Stata 命令：`vecrank yb1 yb2, lags(2) trend(constant) max`

```text

Johansen tests for cointegration
Trend: Constant                           Number of obs  = 298
Sample: 3 thru 300                        Number of lags =   2
--------------------------------------------------------------
                                                      Critical
Maximum                                        Trace     value
   rank  Params           LL  Eigenvalue   statistic        5%
      0      6     7.7024038           .     95.9056     15.41
      1      9     53.736726     0.26579      3.8369      3.76
      2      10    55.655195     0.01279
--------------------------------------------------------------
                                                      Critical
Maximum                        ------Eigenvalue-----     value
   rank  Params           LL                 Maximum        5%
      0      6     7.7024038           .     92.0686     14.07
      1      9     53.736726     0.26579      3.8369      3.76
      2      10    55.655195     0.01279
--------------------------------------------------------------
```

### vecrank: yc1/yc2, lags(2), trend(constant), max

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**7.79e-06**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`vecrank yc1 yc2, lags(2) trend(constant) max`

```text

Johansen tests for cointegration
Trend: Constant                           Number of obs  = 298
Sample: 3 thru 300                        Number of lags =   2
--------------------------------------------------------------
                                                      Critical
Maximum                                        Trace     value
   rank  Params           LL  Eigenvalue   statistic        5%
      0      6     40.113373           .     92.1075     15.41
      1      9     85.475133     0.26246      1.3840*     3.76
      2      10    86.167128     0.00463
--------------------------------------------------------------
                                                      Critical
Maximum                        ------Eigenvalue-----     value
   rank  Params           LL                 Maximum        5%
      0      6     40.113373           .     90.7235     14.07
      1      9     85.475133     0.26246      1.3840      3.76
      2      10    86.167128     0.00463
--------------------------------------------------------------
* selected rank
```

### vecrank: yc1/yc2, lags(1), trend(constant), max

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.43e-06**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`vecrank yc1 yc2, lags(1) trend(constant) max`

```text

Johansen tests for cointegration
Trend: Constant                           Number of obs  = 299
Sample: 2 thru 300                        Number of lags =   1
--------------------------------------------------------------
                                                      Critical
Maximum                                        Trace     value
   rank  Params           LL  Eigenvalue   statistic        5%
      0      2     12.630088           .    145.6968     15.41
      1      5     84.826039     0.38302      1.3049*     3.76
      2      6     85.478493     0.00435
--------------------------------------------------------------
                                                      Critical
Maximum                        ------Eigenvalue-----     value
   rank  Params           LL                 Maximum        5%
      0      2     12.630088           .    144.3919     14.07
      1      5     84.826039     0.38302      1.3049      3.76
      2      6     85.478493     0.00435
--------------------------------------------------------------
* selected rank
```

### var: varsoc lag-order criteria, FPE

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.30e-06**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：Stata 把 BIC 标为 SBIC；AIC/BIC/HQIC 含 scale offset。

Stata 命令：`varsoc y1 y2, maxlag(3)`

```text

Lag-order selection criteria

   Sample: 4 thru 300                                      Number of obs = 297
  +---------------------------------------------------------------------------+
  | Lag |    LL      LR      df    p     FPE       AIC      HQIC      SBIC    |
  |-----+---------------------------------------------------------------------|
  |   0 | -929.314                     1.81434   6.27148   6.28143   6.29635  |
  |   1 | -833.571  191.49*   4  0.000 .978169*  5.65368*  5.68355*   5.7283* |
  |   2 | -830.792  5.5595    4  0.235 .986245    5.6619   5.71169   5.78626  |
  |   3 | -829.174  3.2346    4  0.519 1.00221   5.67794   5.74765   5.85206  |
  +---------------------------------------------------------------------------+
   * optimal lag
   Endogenous: y1 y2
    Exogenous: _cons
```

### var: varsoc BIC/AIC/HQIC after removing scale offset [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.47e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：诊断行；去掉 `2(ln2π+1)` 常数后比较。

Stata 命令：`varsoc y1 y2, maxlag(3)`

```text

Lag-order selection criteria

   Sample: 4 thru 300                                      Number of obs = 297
  +---------------------------------------------------------------------------+
  | Lag |    LL      LR      df    p     FPE       AIC      HQIC      SBIC    |
  |-----+---------------------------------------------------------------------|
  |   0 | -929.314                     1.81434   6.27148   6.28143   6.29635  |
  |   1 | -833.571  191.49*   4  0.000 .978169*  5.65368*  5.68355*   5.7283* |
  |   2 | -830.792  5.5595    4  0.235 .986245    5.6619   5.71169   5.78626  |
  |   3 | -829.174  3.2346    4  0.519 1.00221   5.67794   5.74765   5.85206  |
  +---------------------------------------------------------------------------+
   * optimal lag
   Endogenous: y1 y2
    Exogenous: _cons
```

### kpss: y_rw (H0: trend stationary), maxlag 5

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.24e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`
- 说明：SSC 的 kpss v1.2.3（Baum），非 Stata 内置。

Stata 命令：`kpss y_rw, maxlag(5)`

```text
 
KPSS test for y_rw
 
Maxlag = 5
Autocovariances weighted by Bartlett kernel
 
Critical values for H0: y_rw is trend stationary
 
10%: 0.119  5% : 0.146  2.5%: 0.176  1% : 0.216
 
Lag order    Test statistic
    0           1.52
    1           .771
    2            .52
    3           .395
    4            .32
    5            .27
```

### kpss: y_rw, notrend (H0: level stationary), maxlag 5

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.74e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`kpss y_rw, notrend maxlag(5)`

```text
 
KPSS test for y_rw
 
Maxlag = 5
Autocovariances weighted by Bartlett kernel
 
Critical values for H0: y_rw is level stationary
 
10%: 0.347  5% : 0.463  2.5%: 0.574  1% : 0.739
 
Lag order    Test statistic
    0           23.1
    1           11.7
    2           7.82
    3            5.9
    4           4.75
    5           3.98
```

### kpss: y_ar, notrend (H0: level stationary), maxlag 5

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.10e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`kpss y_ar, notrend maxlag(5)`

```text
 
KPSS test for y_ar
 
Maxlag = 5
Autocovariances weighted by Bartlett kernel
 
Critical values for H0: y_ar is level stationary
 
10%: 0.347  5% : 0.463  2.5%: 0.574  1% : 0.739
 
Lag order    Test statistic
    0           .187
    1           .119
    2          .0936
    3          .0809
    4          .0731
    5          .0682
```

### kpss: y_ar (H0: trend stationary), maxlag 5

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.50e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`kpss y_ar, maxlag(5)`

```text
 
KPSS test for y_ar
 
Maxlag = 5
Autocovariances weighted by Bartlett kernel
 
Critical values for H0: y_ar is trend stationary
 
10%: 0.119  5% : 0.146  2.5%: 0.176  1% : 0.216
 
Lag order    Test statistic
    0           .182
    1           .116
    2          .0912
    3          .0788
    4          .0712
    5          .0664
```

### vec: rank(1) lags(2) trend(constant)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.05e-10**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`vec yc1 yc2, rank(1) lags(2) trend(constant)`

```text

Vector error-correction model

Sample: 3 thru 300                              Number of obs     =        298
                                                AIC               =  -.5132559
Log likelihood =  85.47513                      HQIC              =  -.4685606
Det(Sigma_ml)  =  .0019316                      SBIC              =  -.4015987

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
D_yc1                 4     1.42944   0.0132   3.937633   0.4145
D_yc2                 4     .955316   0.0121   3.605949   0.4620
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
D_yc1        |
        _ce1 |
         L1. |   .3164635   2.202806     0.14   0.886    -4.000958    4.633885
             |
         yc1 |
         LD. |   -1.64227   1.782787    -0.92   0.357    -5.136468    1.851929
             |
         yc2 |
         LD. |    2.46322   2.673711     0.92   0.357    -2.777158    7.703598
             |
       _cons |  -.0803578   .4120605    -0.20   0.845    -.8879816    .7272659
-------------+----------------------------------------------------------------
D_yc2        |
        _ce1 |
         L1. |    .702573   1.472172     0.48   0.633    -2.182831    3.587977
             |
         yc1 |
         LD. |  -1.074613   1.191466    -0.90   0.367    -3.409844    1.260617
             |
         yc2 |
         LD. |   1.609981   1.786885     0.90   0.368     -1.89225    5.112212
             |
       _cons |    .036196   .2753868     0.13   0.895    -.5035523    .5759442
------------------------------------------------------------------------------

Cointegrating equations

Equation           Parms    chi2     P>chi2
-------------------------------------------
_ce1                  1   1.86e+07   0.0000
-------------------------------------------

Identification:  beta is exactly identified

                 Johansen normalization restriction imposed
------------------------------------------------------------------------------
        beta | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
_ce1         |
         yc1 |          1          .        .       .            .           .
         yc2 |  -1.499553   .0003479 -4310.10   0.000    -1.500235   -1.498871
       _cons |  -2.176262          .        .       .            .           .
------------------------------------------------------------------------------
```

### vec: rank(1) lags(2) trend(rconstant)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.49e-10**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`vec yc1 yc2, rank(1) lags(2) trend(rconstant)`

```text

Vector error-correction model

Sample: 3 thru 300                              Number of obs     =        298
                                                AIC               =  -.5106201
Log likelihood =  84.08239                      HQIC              =  -.4708909
Det(Sigma_ml)  =  .0019497                      SBIC              =  -.4113692

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
D_yc1                 3      1.4337   0.0040   1.166424   0.7611
D_yc2                 3     .958153   0.0029   .8436484   0.8390
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
D_yc1        |
        _ce1 |
         L1. |   .3494343   2.213027     0.16   0.875    -3.988019    4.686888
             |
         yc1 |
         LD. |  -1.649016    1.79113    -0.92   0.357    -5.159566    1.861533
             |
         yc2 |
         LD. |   2.487468   2.686191     0.93   0.354    -2.777369    7.752305
-------------+----------------------------------------------------------------
D_yc2        |
        _ce1 |
         L1. |   .7245832   1.478988     0.49   0.624     -2.17418    3.623346
             |
         yc1 |
         LD. |  -1.079117    1.19703    -0.90   0.367    -3.425252    1.267018
             |
         yc2 |
         LD. |   1.626169   1.795208     0.91   0.365    -1.892374    5.144711
------------------------------------------------------------------------------

Cointegrating equations

Equation           Parms    chi2     P>chi2
-------------------------------------------
_ce1                  1   1.86e+07   0.0000
-------------------------------------------

Identification:  beta is exactly identified

                 Johansen normalization restriction imposed
------------------------------------------------------------------------------
        beta | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
_ce1         |
         yc1 |          1          .        .       .            .           .
         yc2 |  -1.499554   .0003479 -4310.08   0.000    -1.500236   -1.498872
       _cons |  -1.993398   .0065533  -304.18   0.000    -2.006242   -1.980554
------------------------------------------------------------------------------
```

### vec: rank(1) lags(1) trend(constant)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.21e-11**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 面板声明：`tsset t`

Stata 命令：`vec yc1 yc2, rank(1) lags(1) trend(constant)`

```text

Vector error-correction model

Sample: 2 thru 300                              Number of obs     =        299
                                                AIC               =  -.5339534
Log likelihood =  84.82604                      HQIC              =  -.5091861
Det(Sigma_ml)  =  .0019437                      SBIC              =  -.4720731

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
D_yc1                 2     1.42461   0.0102   3.052863   0.2173
D_yc2                 2     .952105   0.0091   2.737086   0.2545
----------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
D_yc1        |
        _ce1 |
         L1. |  -.9529484   1.724241    -0.55   0.580    -4.332399    2.426502
             |
       _cons |   .0094086   .2766622     0.03   0.973    -.5328394    .5516566
-------------+----------------------------------------------------------------
D_yc2        |
        _ce1 |
         L1. |  -.1249404    1.15236    -0.11   0.914    -2.383524    2.133643
             |
       _cons |  -.0717612   .1849013    -0.39   0.698    -.4341611    .2906387
------------------------------------------------------------------------------

Cointegrating equations

Equation           Parms    chi2     P>chi2
-------------------------------------------
_ce1                  1   2.04e+07   0.0000
-------------------------------------------

Identification:  beta is exactly identified

                 Johansen normalization restriction imposed
------------------------------------------------------------------------------
        beta | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
_ce1         |
         yc1 |          1          .        .       .            .           .
         yc2 |  -1.499501   .0003323 -4512.17   0.000    -1.500152    -1.49885
       _cons |  -1.839338          .        .       .            .           .
------------------------------------------------------------------------------
```
