# panel（面板）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

`make_balanced(seed=2026, n=30, T=6)`：每 i 先 `u~N(0,1)`；每 t 依次 `x1,x2,z~N(0,1)`，`y=1+0.8x1-0.5x2+u+N(0,0.5²)`，`yb=1(y+logistic>0.9)`，`yc=Poisson(exp(0.5+0.4x1-0.2x2+0.3u))`，`ytob=max(0,y)`。共 180 行。每次换数据后 `xtset id t`。

## 逐条命令、差异与真实输出

### xtgls, panels(correlated)（30×6 Sigma 秩亏）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.39e+00**
- 说明：主面板 30 个体×6 期 → Sigma 30×30 秩≤6；Stata 会打印广义逆警告。

Stata 命令：`xtgls y x1 x2, panels(correlated)`

```text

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

### xtlogit, pa

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.06e-03**

Stata 命令：`xtlogit yb x1 x2, pa`

```text

Iteration 1:  Tolerance = .02080457
Iteration 2:  Tolerance = .00075319
Iteration 3:  Tolerance = 8.363e-06
Iteration 4:  Tolerance = 1.499e-07

GEE population-averaged model                        Number of obs    =    180
Group variable: id                                   Number of groups =     30
Family: Binomial                                     Obs per group:  
Link:   Logit                                                     min =      6
Correlation: exchangeable                                         avg =    6.0
                                                                  max =      6
                                                     Wald chi2(2)     =  12.06
Scale parameter = 1                                  Prob > chi2      = 0.0024

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3288973   .1657736     1.98   0.047      .003987    .6538076
          x2 |  -.4722072   .1589391    -2.97   0.003    -.7837221   -.1606922
       _cons |   .0567476   .1964498     0.29   0.773    -.3282869    .4417821
------------------------------------------------------------------------------
```

### xtlogit, re

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.91e-04**

Stata 命令：`xtlogit yb x1 x2, re`

```text

Fitting comparison model:

Iteration 0:  Log likelihood = -124.72204  
Iteration 1:  Log likelihood =  -118.5659  
Iteration 2:  Log likelihood = -118.55175  
Iteration 3:  Log likelihood = -118.55175  

Fitting full model:

tau =  0.0    Log likelihood = -118.55175
tau =  0.1    Log likelihood = -117.42328
tau =  0.2    Log likelihood = -116.62498
tau =  0.3    Log likelihood = -116.14525
tau =  0.4    Log likelihood =  -115.9987
tau =  0.5    Log likelihood = -116.23753

Iteration 0:  Log likelihood = -115.99869  
Iteration 1:  Log likelihood = -115.86121  
Iteration 2:  Log likelihood = -115.86104  
Iteration 3:  Log likelihood = -115.86104  

Random-effects logistic regression                   Number of obs    =    180
Group variable: id                                   Number of groups =     30

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(2)     =  11.64
Log likelihood = -115.86104                          Prob > chi2      = 0.0030

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3735589   .1892212     1.97   0.048     .0026923    .7444256
          x2 |  -.5379728   .1846367    -2.91   0.004     -.899854   -.1760915
       _cons |   .0566597   .2255393     0.25   0.802    -.3853892    .4987085
-------------+----------------------------------------------------------------
    /lnsig2u |  -.3596422   .6832747                     -1.698836    .9795516
-------------+----------------------------------------------------------------
     sigma_u |   .8354197   .2854106                      .4276638     1.63195
         rho |   .1750156   .0986547                      .0526659    .4473717
------------------------------------------------------------------------------
LR test of rho=0: chibar2(01) = 5.38                   Prob >= chibar2 = 0.010
```

### xtpoisson, re

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.78e-04**

Stata 命令：`xtpoisson yc x1 x2, re`

```text

Fitting Poisson model:

Iteration 0:  Log likelihood =  -311.1283  
Iteration 1:  Log likelihood = -311.12829  

Fitting full model:

Iteration 0:  Log likelihood = -321.00159  
Iteration 1:  Log likelihood = -306.04305  
Iteration 2:  Log likelihood = -305.94502  
Iteration 3:  Log likelihood = -305.94487  
Iteration 4:  Log likelihood = -305.94487  

Random-effects Poisson regression                    Number of obs    =    180
Group variable: id                                   Number of groups =     30

Random effects u_i ~ Gamma                           Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

                                                     Wald chi2(2)     =  49.07
Log likelihood = -305.94487                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4097079   .0645864     6.34   0.000     .2831209    .5362948
          x2 |  -.1800353   .0563245    -3.20   0.001    -.2904292   -.0696414
       _cons |   .5534727   .0820149     6.75   0.000     .3927265    .7142189
-------------+----------------------------------------------------------------
    /lnalpha |  -2.332802    .508462                     -3.329369   -1.336235
-------------+----------------------------------------------------------------
       alpha |   .0970235   .0493328                      .0358157    .2628334
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 10.37                Prob >= chibar2 = 0.001
```

### xtprobit, re

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.16e-04**

Stata 命令：`xtprobit yb x1 x2, re`

```text

Fitting comparison model:

Iteration 0:  Log likelihood = -124.72204  
Iteration 1:  Log likelihood = -118.49992  
Iteration 2:  Log likelihood = -118.48738  
Iteration 3:  Log likelihood = -118.48738  

Fitting full model:

rho =  0.0    Log likelihood = -118.48738
rho =  0.1    Log likelihood = -116.42306
rho =  0.2    Log likelihood =   -115.967
rho =  0.3    Log likelihood = -116.41959

Iteration 0:  Log likelihood =   -115.967  
Iteration 1:  Log likelihood = -115.86686  
Iteration 2:  Log likelihood = -115.86682  
Iteration 3:  Log likelihood = -115.86682  

Random-effects probit regression                     Number of obs    =    180
Group variable: id                                   Number of groups =     30

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(2)     =  12.17
Log likelihood = -115.86682                          Prob > chi2      = 0.0023

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .225042   .1135761     1.98   0.048      .002437    .4476471
          x2 |  -.3273933   .1102183    -2.97   0.003    -.5434173   -.1113693
       _cons |    .032735   .1358526     0.24   0.810    -.2335312    .2990011
-------------+----------------------------------------------------------------
    /lnsig2u |  -1.376401   .6707513                      -2.69105   -.0617527
-------------+----------------------------------------------------------------
     sigma_u |   .5024794   .1685194                       .260403    .9695955
         rho |   .2015876   .1079575                      .0635036    .4845667
------------------------------------------------------------------------------
LR test of rho=0: chibar2(01) = 5.24                   Prob >= chibar2 = 0.011
```

### xtpoisson, fe

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.36e-05**

Stata 命令：`xtpoisson yc x1 x2, fe`

```text

Iteration 0:  Log likelihood = -239.27015  
Iteration 1:  Log likelihood = -217.01214  
Iteration 2:  Log likelihood = -216.94487  
Iteration 3:  Log likelihood = -216.94487  

Conditional fixed-effects Poisson regression         Number of obs    =    180
Group variable: id                                   Number of groups =     30

                                                     Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

                                                     Wald chi2(2)     =  42.33
Log likelihood = -216.94487                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
          yc | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3849351   .0659024     5.84   0.000     .2557687    .5141014
          x2 |  -.1874628   .0610709    -3.07   0.002    -.3071597    -.067766
------------------------------------------------------------------------------
```

### xttobit（随机效应 Tobit，ll(0)）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**7.49e-06**

Stata 命令：`xttobit ytob x1 x2, ll(0)`

```text

Fitting comparison model:

Fitting constant-only model:

Iteration 0:  Log likelihood = -285.37544  
Iteration 1:  Log likelihood = -276.42139  
Iteration 2:  Log likelihood = -276.32237  
Iteration 3:  Log likelihood = -276.32235  

Fitting full model:

Iteration 0:  Log likelihood = -244.57259  
Iteration 1:  Log likelihood = -233.30935  
Iteration 2:  Log likelihood = -233.25517  
Iteration 3:  Log likelihood = -233.25516  

Obtaining starting values for full model:

Iteration 0:  Log likelihood = -174.03144
Iteration 1:  Log likelihood =  -172.5349
Iteration 2:  Log likelihood = -172.48414
Iteration 3:  Log likelihood = -172.48406

Fitting full model:

Iteration 0:  Log likelihood = -175.13395  
Iteration 1:  Log likelihood = -162.42432  
Iteration 2:  Log likelihood = -160.49971  
Iteration 3:  Log likelihood = -160.49077  
Iteration 4:  Log likelihood = -160.49077  

Random-effects tobit regression                     Number of obs     =    180
                                                           Uncensored =    135
Limits: Lower =    0                                    Left-censored =     45
        Upper = +inf                                   Right-censored =      0

Group variable: id                                  Number of groups  =     30
Random effects u_i ~ Gaussian                       Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

Integration method: mvaghermite                     Integration pts.  =     12

                                                    Wald chi2(2)      = 289.67
Log likelihood = -160.49077                         Prob > chi2       = 0.0000

------------------------------------------------------------------------------
        ytob | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8224913   .0536712    15.32   0.000     .7172976    .9276849
          x2 |  -.4449452   .0470239    -9.46   0.000    -.5371104   -.3527799
       _cons |   .9089295   .1805571     5.03   0.000     .5550441    1.262815
-------------+----------------------------------------------------------------
    /sigma_u |   .9535379   .1375918     6.93   0.000     .6838629    1.223213
    /sigma_e |   .5097508   .0342776    14.87   0.000     .4425679    .5769336
-------------+----------------------------------------------------------------
         rho |   .7777348    .054799                      .6568746    .8697442
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 145.53             Prob >= chibar2 = 0.000
```

### xtlogit, fe（条件 logistic）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.40e-06**
- 说明：Stata 丢弃全 0/全 1 组（e(N)=156）。

Stata 命令：`xtlogit yb x1 x2, fe`

```text
note: multiple positive outcomes within groups encountered.
note: 4 groups (24 obs) omitted because of all positive or
      all negative outcomes.

Iteration 0:  Log likelihood = -61.700878  
Iteration 1:  Log likelihood = -61.585155  
Iteration 2:  Log likelihood = -61.585071  
Iteration 3:  Log likelihood = -61.585071  

Conditional fixed-effects logistic regression        Number of obs    =    156
Group variable: id                                   Number of groups =     26

                                                     Obs per group:
                                                                  min =      6
                                                                  avg =    6.0
                                                                  max =      6

                                                     LR chi2(2)       =  12.51
Log likelihood = -61.585071                          Prob > chi2      = 0.0019

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3217283   .1916301     1.68   0.093    -.0538597    .6973164
          x2 |  -.5659441   .1893309    -2.99   0.003    -.9370258   -.1948625
------------------------------------------------------------------------------
```
