# postest（估计后检验）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

全部用 Stata 自带 `sysuse auto, clear`（74 辆汽车）；Poisson 相关用 `auto.dropna(subset=['rep78'])` 送入 Stata。每条先跑相应的 `regress`/`logit`/`poisson`/`tobit` 再执行后估计命令；解析 delta-method 仲裁行是 Python 侧计算，无独立 Stata 输出，此处给出其依赖的同一估计命令输出。

## 逐条命令、差异与真实输出

### nlcom: ratio _b[weight]/_b[foreign]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.34e-05**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`regress mpg weight foreign`

```text

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     69.75
       Model |   1619.2877         2  809.643849   Prob > F        =    0.0000
    Residual |  824.171761        71   11.608053   R-squared       =    0.6627
-------------+----------------------------------   Adj R-squared   =    0.6532
       Total |  2443.45946        73  33.4720474   Root MSE        =    3.4071

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0065879   .0006371   -10.34   0.000    -.0078583   -.0053175
     foreign |  -1.650029   1.075994    -1.53   0.130      -3.7955    .4954422
       _cons |    41.6797   2.165547    19.25   0.000     37.36172    45.99768
------------------------------------------------------------------------------
```

Stata 命令：`nlcom _b[weight]/_b[foreign]`

```text

       _nl_1: _b[weight]/_b[foreign]

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |   .0039926    .002395     1.67   0.095    -.0007015    .0086866
------------------------------------------------------------------------------
```

### predict poisson: n

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.44e-09**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`poisson rep78 mpg weight`

```text

Iteration 0:  Log likelihood = -114.45061  
Iteration 1:  Log likelihood = -114.45061  

Poisson regression                                      Number of obs =     69
                                                        LR chi2(2)    =   3.45
                                                        Prob > chi2   = 0.1778
Log likelihood = -114.45061                             Pseudo R2     = 0.0149

------------------------------------------------------------------------------
       rep78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
         mpg |   .0098722   .0178692     0.55   0.581    -.0251509    .0448952
      weight |  -.0000876   .0001383    -0.63   0.527    -.0003587    .0001835
       _cons |    1.27358   .7606708     1.67   0.094    -.2173069    2.764468
------------------------------------------------------------------------------
```

Stata 命令：`predict double po_n, n`

```text

```

Stata 命令：`summarize po_n`（展示 predict 生成的 `po_n` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        po_n |         74    3.408976    .4115564   2.632999   4.480175
```

### lincom: weight + mpg (logit, z)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**7.81e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`lincom weight + mpg`

```text

 ( 1)  [foreign]weight + [foreign]mpg = 0

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
         (1) |  -.1724936   .0926886    -1.86   0.063    -.3541599    .0091727
------------------------------------------------------------------------------
```

### tobit: SE of /sigma（delta method，Python 侧仲裁）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.28e-10**
- 说明：Stata 打印 `/sigma` 与 `var(e.mpg)` 行；SE 的 delta 变换在 Python 侧完成。

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

### predict logit: pr

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.59e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`predict double l_pr, pr`

```text

```

Stata 命令：`summarize l_pr`（展示 predict 生成的 `l_pr` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        l_pr |         74    .2972973    .3052979    .000729   .8980594
```

### predict tobit: stdf adds sigma^2

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.17e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_stdf, stdf`

```text

```

Stata 命令：`summarize t_stdf`（展示 predict 生成的 `t_stdf` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      t_stdf |         74    3.878611    .0545076   3.825612   4.101866
```

Stata 命令：`predict double t_stdp, stdp`

```text

```

Stata 命令：`summarize t_stdp`（展示 predict 生成的 `t_stdp` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      t_stdp |         74    .8375728    .2187033    .580918   1.589798
```

### margins: logit dydx(weight) at(mpg=20)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.99e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`margins, dydx(weight) at(mpg=20)`

```text

Average marginal effects                                    Number of obs = 74
Model VCE: OIM

Expression: Pr(foreign), predict()
dy/dx wrt:  weight
At: mpg = 20

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   -.000352   1.78e-06  -197.74   0.000    -.0003555   -.0003485
------------------------------------------------------------------------------
```

### margins: logit AME at(mpg=20), analytic delta（Python 仲裁）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.97e-10**
- 说明：仲裁为 Python 侧计算。

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`margins, dydx(weight) at(mpg=20)`

```text

Average marginal effects                                    Number of obs = 74
Model VCE: OIM

Expression: Pr(foreign), predict()
dy/dx wrt:  weight
At: mpg = 20

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |   -.000352   1.78e-06  -197.74   0.000    -.0003555   -.0003485
------------------------------------------------------------------------------
```

### predict tobit: stdp

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.11e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_stdp, stdp`

```text

```

Stata 命令：`summarize t_stdp`（展示 predict 生成的 `t_stdp` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      t_stdp |         74    .8375728    .2187033    .580918   1.589798
```

### tobit: SEs of design coefficients（Python 侧）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.09e-10**
- 说明：SE 从 e(V) 读取，无独立 Stata 输出。

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

### predict tobit: stdf

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.09e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_stdf, stdf`

```text

```

Stata 命令：`summarize t_stdf`（展示 predict 生成的 `t_stdf` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      t_stdf |         74    3.878611    .0545076   3.825612   4.101866
```

### tobit: sigma point estimate（Python 侧）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.09e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

### test: single coefficient (logit, Wald chi2)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.91e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`test weight`

```text

 ( 1)  [foreign]weight = 0

           chi2(  1) =   14.91
         Prob > chi2 =    0.0001
```

### test: constraint weight=0 (logit)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.91e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`test weight=0`

```text

 ( 1)  [foreign]weight = 0

           chi2(  1) =   14.91
         Prob > chi2 =    0.0001
```

### predict logit: xb

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.11e-10**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`predict double l_xb, xb`

```text

```

Stata 命令：`summarize l_xb`（展示 predict 生成的 `l_xb` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        l_xb |         74   -1.678202    2.321509  -7.223107   2.175845
```

### testnl: single nonlinear constraint

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.13e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`regress mpg weight foreign`

```text

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     69.75
       Model |   1619.2877         2  809.643849   Prob > F        =    0.0000
    Residual |  824.171761        71   11.608053   R-squared       =    0.6627
-------------+----------------------------------   Adj R-squared   =    0.6532
       Total |  2443.45946        73  33.4720474   Root MSE        =    3.4071

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0065879   .0006371   -10.34   0.000    -.0078583   -.0053175
     foreign |  -1.650029   1.075994    -1.53   0.130      -3.7955    .4954422
       _cons |    41.6797   2.165547    19.25   0.000     37.36172    45.99768
------------------------------------------------------------------------------
```

Stata 命令：`testnl exp(_b[weight])=1`

```text

  (1)  exp(_b[weight]) = 1

               chi2(1) =      107.63
           Prob > chi2 =        0.0000
```

### margins: logit dydx(weight) 平均边际效应

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.07e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`margins, dydx(weight)`

```text

Average marginal effects                                    Number of obs = 74
Model VCE: OIM

Expression: Pr(foreign), predict()
dy/dx wrt:  weight

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0004569   .0000571    -8.01   0.000    -.0005688   -.0003451
------------------------------------------------------------------------------
```

### predict logit: stdp

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.80e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`predict double l_stdp, stdp`

```text

```

Stata 命令：`summarize l_stdp`（展示 predict 生成的 `l_stdp` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      l_stdp |         74    .7148099     .296436   .3625372   1.664227
```

### margins: logit AME SE, analytic delta（Python 仲裁）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.36e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`margins, dydx(weight)`

```text

Average marginal effects                                    Number of obs = 74
Model VCE: OIM

Expression: Pr(foreign), predict()
dy/dx wrt:  weight

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0004569   .0000571    -8.01   0.000    -.0005688   -.0003451
------------------------------------------------------------------------------
```

### nlcom: exp(_b[weight]) (nonlinear, z)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.87e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`regress mpg weight foreign`

```text

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     69.75
       Model |   1619.2877         2  809.643849   Prob > F        =    0.0000
    Residual |  824.171761        71   11.608053   R-squared       =    0.6627
-------------+----------------------------------   Adj R-squared   =    0.6532
       Total |  2443.45946        73  33.4720474   Root MSE        =    3.4071

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0065879   .0006371   -10.34   0.000    -.0078583   -.0053175
     foreign |  -1.650029   1.075994    -1.53   0.130      -3.7955    .4954422
       _cons |    41.6797   2.165547    19.25   0.000     37.36172    45.99768
------------------------------------------------------------------------------
```

Stata 命令：`nlcom exp(_b[weight])`

```text

       _nl_1: exp(_b[weight])

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |   .9934338   .0006329  1569.58   0.000     .9921932    .9946743
------------------------------------------------------------------------------
```

### testnl: parenthesised joint form

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.86e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`regress mpg weight foreign`

```text

      Source |       SS           df       MS      Number of obs   =        74
-------------+----------------------------------   F(2, 71)        =     69.75
       Model |   1619.2877         2  809.643849   Prob > F        =    0.0000
    Residual |  824.171761        71   11.608053   R-squared       =    0.6627
-------------+----------------------------------   Adj R-squared   =    0.6532
       Total |  2443.45946        73  33.4720474   Root MSE        =    3.4071

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0065879   .0006371   -10.34   0.000    -.0078583   -.0053175
     foreign |  -1.650029   1.075994    -1.53   0.130      -3.7955    .4954422
       _cons |    41.6797   2.165547    19.25   0.000     37.36172    45.99768
------------------------------------------------------------------------------
```

Stata 命令：`testnl (_b[weight]=1) (_b[foreign]=0)`

```text

  (1)  _b[weight] = 1
  (2)  _b[foreign] = 0

               chi2(2) =  3844373.73
           Prob > chi2 =        0.0000
```

### test: joint (logit, Wald chi2)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.63e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`test weight mpg`

```text

 ( 1)  [foreign]weight = 0
 ( 2)  [foreign]mpg = 0

           chi2(  2) =   17.78
         Prob > chi2 =    0.0001
```

### predict tobit: e(17,.)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.01e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_e_17, e(17,.)`

```text

```

Stata 命令：`summarize t_e_17`（展示 predict 生成的 `t_e_17` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
      t_e_17 |         74    22.75106    3.383843   18.18934   30.89738
```

### tobit: design coefficient point estimates（Python 侧）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.53e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

### predict tobit: xb

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.40e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_xb, xb`

```text

```

Stata 命令：`summarize t_xb`（展示 predict 生成的 `t_xb` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        t_xb |         74    20.69188    5.491782     7.1901   30.89561
```

### predict tobit: ystar(17,.)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.46e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`tobit mpg weight foreign, ll(17)`

```text

Refining starting values:

Grid node 0:  Log likelihood = -169.34168

Fitting full model:

Iteration 0:  Log likelihood = -169.34168  
Iteration 1:  Log likelihood =  -163.0021  
Iteration 2:  Log likelihood = -162.52616  
Iteration 3:  Log likelihood = -162.52596  
Iteration 4:  Log likelihood = -162.52596  

Tobit regression                                    Number of obs     =     74
                                                           Uncensored =     56
Limits: Lower =   17                                    Left-censored =     18
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        =  76.31
                                                    Prob > chi2       = 0.0000
Log likelihood = -162.52596                         Pseudo R2         = 0.1901

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0077979   .0008702    -8.96   0.000    -.0095325   -.0060632
     foreign |  -2.336203   1.259567    -1.85   0.068    -4.847103    .1746966
       _cons |   44.93177   2.792185    16.09   0.000     39.36565    50.49789
-------------+----------------------------------------------------------------
   var(e.mpg)|   14.29784   2.717956                      9.788031    20.88554
------------------------------------------------------------------------------
```

Stata 命令：`predict double t_ystar_17, ystar(17,.)`

```text

```

Stata 命令：`summarize t_ystar_17`（展示 predict 生成的 `t_ystar_17` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
  t_ystar_17 |         74    21.93455    3.995395   17.00564   30.89572
```

### nlcom: exp(_b[weight]) after logit

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.13e-11**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`logit foreign weight mpg`

```text

Iteration 0:  Log likelihood =  -45.03321  
Iteration 1:  Log likelihood = -29.238536  
Iteration 2:  Log likelihood = -27.244139  
Iteration 3:  Log likelihood = -27.175277  
Iteration 4:  Log likelihood = -27.175156  
Iteration 5:  Log likelihood = -27.175156  

Logistic regression                                     Number of obs =     74
                                                        LR chi2(2)    =  35.72
                                                        Prob > chi2   = 0.0000
Log likelihood = -27.175156                             Pseudo R2     = 0.3966

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0039067   .0010116    -3.86   0.000    -.0058894    -.001924
         mpg |  -.1685869   .0919175    -1.83   0.067    -.3487418     .011568
       _cons |   13.70837   4.518709     3.03   0.002     4.851859    22.56487
------------------------------------------------------------------------------
```

Stata 命令：`nlcom exp(_b[weight])`

```text

       _nl_1: exp(_b[weight])

------------------------------------------------------------------------------
     foreign | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |   .9961009   .0010077   988.52   0.000     .9941259    .9980759
------------------------------------------------------------------------------
```
