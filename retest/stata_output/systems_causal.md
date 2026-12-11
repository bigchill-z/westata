# systems_causal（系统/因果/重抽样）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

处理效应用 `treatment_frame()`（seed=7,n=400，`t=1(u<logit(0.6x1-0.4x2))`，`y=2t+x1+0.5x2+N(0,1)`）；弱效应 permute 用 seed=2024,n=80，`x~N(0,1)`、`y=0.05x+N(0,1)`；jackknife/bootstrap/permute 的 auto 部分用 `sysuse auto, clear`。

## 逐条命令、差异与真实输出

### teffects nnmatch ATET, nneighbor(1)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**7.12e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`teffects nnmatch (y x1 x2) (t), atet`

```text

Treatment-effects estimation                   Number of obs      =        400
Estimator      : nearest-neighbor matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Distance metric: Mahalanobis                                  max =          1
------------------------------------------------------------------------------
             |              AI robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
           t |
   (1 vs 0)  |   1.893276   .1359368    13.93   0.000     1.626845    2.159707
------------------------------------------------------------------------------
```

### teffects nnmatch ATE, nneighbor(1)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.09e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`teffects nnmatch (y x1 x2) (t)`

```text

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
   (1 vs 0)  |   1.971774   .1199331    16.44   0.000      1.73671    2.206839
------------------------------------------------------------------------------
```

### teffects nnmatch ATE, nneighbor(3)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.53e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`teffects nnmatch (y x1 x2) (t), nneighbor(3)`

```text

Treatment-effects estimation                   Number of obs      =        400
Estimator      : nearest-neighbor matching     Matches: requested =          3
Outcome model  : matching                                     min =          3
Distance metric: Mahalanobis                                  max =          3
------------------------------------------------------------------------------
             |              AI robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATE          |
           t |
   (1 vs 0)  |   2.005732   .1100543    18.22   0.000     1.790029    2.221434
------------------------------------------------------------------------------
```

### permute: Monte Carlo p-value across 6 seeds（弱效应 400 reps）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.21e-02**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：6 seed 中给出前 3 个，另 3 个为 44/55/66。

Stata 命令：`permute x tx = _b[x], reps(400) seed(11): regress y x`

```text
(running regress on estimation sample)

Permutations (400): .........10.........20.........30.........40.........50....
> .....60.........70.........80.........90.........100.........110.........120.
> ........130.........140.........150.........160.........170.........180......
> ...190.........200.........210.........220.........230.........240.........25
> 0.........260.........270.........280.........290.........300.........310....
> .....320.........330.........340.........350.........360.........370.........
> 380.........390.........400 done

Monte Carlo permutation results                    Number of observations =  80
Permutation variable: x                            Number of permutations = 400

      Command: regress y x
           tx: _b[x]

-------------------------------------------------------------------------------
             |                                               Monte Carlo error
             |                                              -------------------
           T |    T(obs)       Test       c       n      p  SE(p)   [95% CI(p)]
-------------+-----------------------------------------------------------------
          tx | -.0251147      lower     176     400  .4400  .0248  .3907  .4902
             |                upper     224     400  .5600  .0248  .5098  .6093
             |            two-sided                  .8800  .0162  .8482  .9118
-------------------------------------------------------------------------------
Notes: For lower one-sided test, c = #{T <= T(obs)} and p = p_lower = c/n.
       For upper one-sided test, c = #{T >= T(obs)} and p = p_upper = c/n.
       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.
```

Stata 命令：`permute x tx = _b[x], reps(400) seed(22): regress y x`

```text
(running regress on estimation sample)

Permutations (400): .........10.........20.........30.........40.........50....
> .....60.........70.........80.........90.........100.........110.........120.
> ........130.........140.........150.........160.........170.........180......
> ...190.........200.........210.........220.........230.........240.........25
> 0.........260.........270.........280.........290.........300.........310....
> .....320.........330.........340.........350.........360.........370.........
> 380.........390.........400 done

Monte Carlo permutation results                    Number of observations =  80
Permutation variable: x                            Number of permutations = 400

      Command: regress y x
           tx: _b[x]

-------------------------------------------------------------------------------
             |                                               Monte Carlo error
             |                                              -------------------
           T |    T(obs)       Test       c       n      p  SE(p)   [95% CI(p)]
-------------+-----------------------------------------------------------------
          tx | -.0251147      lower     165     400  .4125  .0246  .3638  .4625
             |                upper     235     400  .5875  .0246  .5375  .6362
             |            two-sided                  .8250  .0190  .7878  .8622
-------------------------------------------------------------------------------
Notes: For lower one-sided test, c = #{T <= T(obs)} and p = p_lower = c/n.
       For upper one-sided test, c = #{T >= T(obs)} and p = p_upper = c/n.
       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.
```

Stata 命令：`permute x tx = _b[x], reps(400) seed(33): regress y x`

```text
(running regress on estimation sample)

Permutations (400): .........10.........20.........30.........40.........50....
> .....60.........70.........80.........90.........100.........110.........120.
> ........130.........140.........150.........160.........170.........180......
> ...190.........200.........210.........220.........230.........240.........25
> 0.........260.........270.........280.........290.........300.........310....
> .....320.........330.........340.........350.........360.........370.........
> 380.........390.........400 done

Monte Carlo permutation results                    Number of observations =  80
Permutation variable: x                            Number of permutations = 400

      Command: regress y x
           tx: _b[x]

-------------------------------------------------------------------------------
             |                                               Monte Carlo error
             |                                              -------------------
           T |    T(obs)       Test       c       n      p  SE(p)   [95% CI(p)]
-------------+-----------------------------------------------------------------
          tx | -.0251147      lower     162     400  .4050  .0245  .3565  .4549
             |                upper     238     400  .5950  .0245  .5451  .6435
             |            two-sided                  .8100  .0196  .7716  .8484
-------------------------------------------------------------------------------
Notes: For lower one-sided test, c = #{T <= T(obs)} and p = p_lower = c/n.
       For upper one-sided test, c = #{T >= T(obs)} and p = p_upper = c/n.
       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.
```

### permute: same seed not replicate-reproducible

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.98e-03**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`set seed 20241024`

```text

```

Stata 命令：`permute weight bweight = _b[weight], reps(200) seed(20241024) nodots: regress price mpg weight`

```text

Monte Carlo permutation results                    Number of observations =  74
Permutation variable: weight                       Number of permutations = 200

      Command: regress price mpg weight
      bweight: _b[weight]

-------------------------------------------------------------------------------
             |                                               Monte Carlo error
             |                                              -------------------
           T |    T(obs)       Test       c       n      p  SE(p)   [95% CI(p)]
-------------+-----------------------------------------------------------------
     bweight |  1.746559      lower     200     200 1.0000  .0000  .9817 1.0000
             |                upper       0     200  .0000  .0000  .0000  .0183
             |            two-sided                  .0000  .0000      .      .
-------------------------------------------------------------------------------
Notes: For lower one-sided test, c = #{T <= T(obs)} and p = p_lower = c/n.
       For upper one-sided test, c = #{T >= T(obs)} and p = p_upper = c/n.
       For two-sided test, p = 2*min(p_lower, p_upper); SE and CI approximate.
```

### jackknife: mean

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.58e-06**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`set seed 20241024`

```text

```

Stata 命令：`jackknife: mean mpg`

```text
(running mean on estimation sample)

Jackknife replications (74): .........10.........20.........30.........40......
> ...50.........60.........70.... done

Mean estimation                             Number of obs = 74
                                            Replications  = 74

--------------------------------------------------------------
             |              Jackknife
             |       Mean   std. err.     [95% conf. interval]
-------------+------------------------------------------------
         mpg |    21.2973   .6725542       19.9569     22.6377
--------------------------------------------------------------
```

### jackknife, mse: regress

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.12e-07**

Stata 命令：`jackknife, mse: regress mpg weight`

```text
(running regress on estimation sample)

Jackknife replications (74): .........10.........20.........30.........40......
> ...50.........60.........70.... done

Linear regression                                       Number of obs =     74
                                                        Replications  =     74
                                                        F(1, 73)      = 102.02
                                                        Prob > F      = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |              Jknife *
         mpg | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005949   -10.10   0.000    -.0071943   -.0048231
       _cons |   39.44028   2.022035    19.51   0.000     35.41037    43.47019
------------------------------------------------------------------------------
```

### jackknife: regress (pseudovalue VCE)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.11e-07**

Stata 命令：`jackknife: regress mpg weight`

```text
(running regress on estimation sample)

Jackknife replications (74): .........10.........20.........30.........40......
> ...50.........60.........70.... done

Linear regression                                       Number of obs =     74
                                                        Replications  =     74
                                                        F(1, 73)      = 102.02
                                                        Prob > F      = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |              Jackknife
         mpg | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005949   -10.10   0.000    -.0071943   -.0048231
       _cons |   39.44028   2.022035    19.51   0.000     35.41037    43.47019
------------------------------------------------------------------------------
```

### nl exp decay, Stata start values supplied

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.73e-07**
- 说明：Stata 侧本条 sweep 中就非 quiet 打印过。

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`nl (price = {b0}*exp({b1}*mpg))`

```text

Iteration 0:  Residual SS =  3.448e+09  
Iteration 1:  Residual SS =  6.351e+08  
Iteration 2:  Residual SS =  5.722e+08  
Iteration 3:  Residual SS =  4.703e+08  
Iteration 4:  Residual SS =  4.539e+08  
Iteration 5:  Residual SS =  4.538e+08  
Iteration 6:  Residual SS =  4.538e+08  
Iteration 7:  Residual SS =  4.538e+08  
Iteration 8:  Residual SS =  4.538e+08  
Iteration 9:  Residual SS =  4.538e+08  
Iteration 10: Residual SS =  4.538e+08  

      Source |      SS            df       MS
-------------+----------------------------------    Number of obs =         74
       Model |  2.994e+09          2  1.4970e+09    R-squared     =     0.8684
    Residual |  4.538e+08         72   6303324.9    Adj R-squared =     0.8647
-------------+----------------------------------    Root MSE      =   2510.642
       Total |  3.448e+09         74  46592355.7    Res. dev.     =   1366.563

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         /b0 |   19581.42   3931.169     4.98   0.000     11744.77    27418.06
         /b1 |  -.0569546   .0105899    -5.38   0.000    -.0780652    -.035844
------------------------------------------------------------------------------
```

### nl default start values (convergence gap)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.67e-07**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`nl (price = {b0}*exp({b1}*mpg))`

```text

Iteration 0:  Residual SS =  3.448e+09  
Iteration 1:  Residual SS =  6.351e+08  
Iteration 2:  Residual SS =  5.722e+08  
Iteration 3:  Residual SS =  4.703e+08  
Iteration 4:  Residual SS =  4.539e+08  
Iteration 5:  Residual SS =  4.538e+08  
Iteration 6:  Residual SS =  4.538e+08  
Iteration 7:  Residual SS =  4.538e+08  
Iteration 8:  Residual SS =  4.538e+08  
Iteration 9:  Residual SS =  4.538e+08  
Iteration 10: Residual SS =  4.538e+08  

      Source |      SS            df       MS
-------------+----------------------------------    Number of obs =         74
       Model |  2.994e+09          2  1.4970e+09    R-squared     =     0.8684
    Residual |  4.538e+08         72   6303324.9    Adj R-squared =     0.8647
-------------+----------------------------------    Root MSE      =   2510.642
       Total |  3.448e+09         74  46592355.7    Res. dev.     =   1366.563

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         /b0 |   19581.42   3931.169     4.98   0.000     11744.77    27418.06
         /b1 |  -.0569546   .0105899    -5.38   0.000    -.0780652    -.035844
------------------------------------------------------------------------------
```

### nl power function

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.22e-07**

Stata 命令：`nl (price = {b0}*mpg^{b1})`

```text

Iteration 0:  Residual SS =  3.448e+09  
Iteration 1:  Residual SS =  6.351e+08  
Iteration 2:  Residual SS =  6.017e+08  
Iteration 3:  Residual SS =  5.863e+08  
Iteration 4:  Residual SS =  5.793e+08  
Iteration 5:  Residual SS =  5.745e+08  
Iteration 6:  Residual SS =  5.683e+08  
Iteration 7:  Residual SS =  5.594e+08  
Iteration 8:  Residual SS =  5.479e+08  
Iteration 9:  Residual SS =  5.346e+08  
Iteration 10: Residual SS =  5.278e+08  
Iteration 11: Residual SS =  5.077e+08  
Iteration 12: Residual SS =  4.879e+08  
Iteration 13: Residual SS =  4.413e+08  
Iteration 14: Residual SS =  4.194e+08  
Iteration 15: Residual SS =  4.194e+08  
Iteration 16: Residual SS =  4.194e+08  
Iteration 17: Residual SS =  4.194e+08  

      Source |      SS            df       MS
-------------+----------------------------------    Number of obs =         74
       Model |  3.028e+09          2  1.5142e+09    R-squared     =     0.8784
    Residual |  4.194e+08         72  5824781.84    Adj R-squared =     0.8750
-------------+----------------------------------    Root MSE      =   2413.458
       Total |  3.448e+09         74  46592355.7    Res. dev.     =    1360.72

------------------------------------------------------------------------------
       price | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         /b0 |   215638.9   116244.4     1.86   0.068    -16090.07    447367.9
         /b1 |  -1.192753   .1866469    -6.39   0.000    -1.564826   -.8206789
------------------------------------------------------------------------------
```

### bootstrap SE of mean（100 reps）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.12e-07**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`set seed 20241024`

```text

```

Stata 命令：`bootstrap, reps(100) seed(20241024) nodots: mean mpg`

```text

Mean estimation                            Number of obs =  74
                                           Replications  = 100

--------------------------------------------------------------
             |   Observed   Bootstrap         Normal-based
             |       mean   std. err.     [95% conf. interval]
-------------+------------------------------------------------
         mpg |    21.2973   .7628594      19.80212    22.79247
--------------------------------------------------------------
```

### nl quadratic with additive constant

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.33e-08**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`nl (mpg = {b0} + {b1}*weight + {b2}*weight^2)`

```text

Iteration 0:  Residual SS =      36008  
Iteration 1:  Residual SS =  800.93753  
Iteration 2:  Residual SS =  800.93749  

      Source |      SS            df       MS
-------------+----------------------------------    Number of obs =         74
       Model |   1642.522          2  821.260986    R-squared     =     0.6722
    Residual |  800.93749         71  11.2808097    Adj R-squared =     0.6630
-------------+----------------------------------    Root MSE      =   3.358692
       Total |  2443.4595         73  33.4720474    Res. dev.     =     386.25

------------------------------------------------------------------------------
         mpg | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         /b0 |   51.18308   5.767884     8.87   0.000     39.68225    62.68392
         /b1 |  -.0141581   .0038835    -3.65   0.001    -.0219016   -.0064145
         /b2 |   1.32e-06   6.26e-07     2.12   0.038     7.67e-08    2.57e-06
------------------------------------------------------------------------------
Note: Parameter b0 is used as a constant term during estimation.
```

### bootstrap: SE over 3 further seeds（200 reps each）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.13e-08**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`bootstrap, reps(200) seed(101): regress mpg weight`

```text
(running regress on estimation sample)

Bootstrap replications (200): .........10.........20.........30.........40.....
> ....50.........60.........70.........80.........90.........100.........110...
> ......120.........130.........140.........150.........160.........170........
> .180.........190.........200 done

Linear regression                                       Number of obs =     74
                                                        Replications  =    200
                                                        Wald chi2(1)  = 111.81
                                                        Prob > chi2   = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |   Observed   Bootstrap                         Normal-based
         mpg | coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005683   -10.57   0.000    -.0071225   -.0048949
       _cons |   39.44028   1.913154    20.62   0.000     35.69057       43.19
------------------------------------------------------------------------------
```

Stata 命令：`bootstrap, reps(200) seed(202): regress mpg weight`

```text
(running regress on estimation sample)

Bootstrap replications (200): .........10.........20.........30.........40.....
> ....50.........60.........70.........80.........90.........100.........110...
> ......120.........130.........140.........150.........160.........170........
> .180.........190.........200 done

Linear regression                                       Number of obs =     74
                                                        Replications  =    200
                                                        Wald chi2(1)  = 129.56
                                                        Prob > chi2   = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |   Observed   Bootstrap                         Normal-based
         mpg | coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005279   -11.38   0.000    -.0070433   -.0049741
       _cons |   39.44028   1.801697    21.89   0.000     35.90902    42.97154
------------------------------------------------------------------------------
```

Stata 命令：`bootstrap, reps(200) seed(303): regress mpg weight`

```text
(running regress on estimation sample)

Bootstrap replications (200): .........10.........20.........30.........40.....
> ....50.........60.........70.........80.........90.........100.........110...
> ......120.........130.........140.........150.........160.........170........
> .180.........190.........200 done

Linear regression                                       Number of obs =     74
                                                        Replications  =    200
                                                        Wald chi2(1)  = 107.50
                                                        Prob > chi2   = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |   Observed   Bootstrap                         Normal-based
         mpg | coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087   .0005795   -10.37   0.000    -.0071445   -.0048728
       _cons |   39.44028   1.929324    20.44   0.000     35.65888    43.22169
------------------------------------------------------------------------------
```

### bootstrap SE of regress（100 reps）

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**8.70e-09**

Stata 命令：`sysuse auto, clear`

```text
(1978 automobile data)
```

Stata 命令：`set seed 20241024`

```text

```

Stata 命令：`bootstrap, reps(100) seed(20241024) nodots: regress mpg weight`

```text

Linear regression                                       Number of obs =     74
                                                        Replications  =    100
                                                        Wald chi2(1)  =  95.45
                                                        Prob > chi2   = 0.0000
                                                        R-squared     = 0.6515
                                                        Adj R-squared = 0.6467
                                                        Root MSE      = 3.4389

------------------------------------------------------------------------------
             |   Observed   Bootstrap                         Normal-based
         mpg | coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
      weight |  -.0060087    .000615    -9.77   0.000    -.0072141   -.0048033
       _cons |   39.44028   2.115344    18.64   0.000     35.29429    43.58628
------------------------------------------------------------------------------
```
