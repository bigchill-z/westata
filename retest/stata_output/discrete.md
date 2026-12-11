# discrete（离散/计数/有序模型）：Stata 命令与真实输出

> 本文件由 `retest/_capture_all_stata.py` 生成。数据用 sweep 相同的随机种子与调用顺序重建，
> 送入**实时 StataNow 19.5 (MP)**，逐条运行裸命令（不加 `quietly`）并原样抄录 Stata 打印输出。
> 只驱动 Stata，未运行 westata 估计代码。判定数值见 `retest/REPORT_DIFF_GT_1E-11.md`。

## 数据来源与重建方法

`make_data(seed=20261024, n=600)`：`x1,x2~N(0,1)`；`grpf∈{0,1,2}`、`g∈{0..9}`；`yb~Bernoulli(logit(0.4+0.7x1-0.5x2))`；`y_c~Poisson(exp(0.3+0.5x1-0.3x2))`；`y_nb~NB2(alpha=0.5)`；`y_zi/y_zinb` 零膨胀；`ycat` 4 类有序；`w∈{1,2,3}`。ztp/tnbreg 用 `sub_nb = df[df.y_nb>0]`（本 seed 365 行）。会话开始 `set type double`。

## 逐条命令、差异与真实输出

### poisson cov_type='HC1' == 'HC0'

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.51e-03**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：westata-only 检查；`stata_command` 记为 robust，这里给出 Stata `vce(robust)` 的真实输出。

Stata 命令：`poisson y_c x1 x2, vce(robust)`

```text

Iteration 0:  Log pseudolikelihood = -871.58601  
Iteration 1:  Log pseudolikelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        Wald chi2(2)  = 295.93
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -871.58601                       Pseudo R2     = 0.1349

------------------------------------------------------------------------------
             |               Robust
         y_c | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0317113    14.81   0.000     .4075638    .5318699
          x2 |  -.3079105   .0321945    -9.56   0.000    -.3710105   -.2448105
       _cons |   .3169119   .0351285     9.02   0.000     .2480613    .3857626
------------------------------------------------------------------------------
```

### zinb, inflate(x1 x2) / full e(V) / e() scalars 等

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.92e-06**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：同命令覆盖 zinb 的 4 个条目。

Stata 命令：`zinb y_zinb x1 x2, inflate(x1 x2)`

```text

Fitting constant-only model:

Iteration 0:  Log likelihood = -632.83011  
Iteration 1:  Log likelihood = -618.28076  
Iteration 2:  Log likelihood =  -599.6106  (not concave)
Iteration 3:  Log likelihood = -597.54909  
Iteration 4:  Log likelihood = -592.26691  
Iteration 5:  Log likelihood = -589.89688  
Iteration 6:  Log likelihood = -586.84474  
Iteration 7:  Log likelihood = -586.30462  
Iteration 8:  Log likelihood = -586.28375  
Iteration 9:  Log likelihood = -586.28372  

Fitting full model:

Iteration 0:  Log likelihood = -586.28372  
Iteration 1:  Log likelihood = -581.05143  
Iteration 2:  Log likelihood = -572.62103  
Iteration 3:  Log likelihood =  -572.3776  
Iteration 4:  Log likelihood = -572.32747  
Iteration 5:  Log likelihood = -572.32706  
Iteration 6:  Log likelihood = -572.32706  

Zero-inflated negative binomial regression              Number of obs =    600
Inflation model: logit                                  Nonzero obs   =    176
                                                        Zero obs      =    424
                                                        LR chi2(2)    =  27.91
Log likelihood = -572.3271                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
      y_zinb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_zinb       |
          x1 |    .608426   .1071686     5.68   0.000     .3983795    .8184725
          x2 |  -.1563822   .0953013    -1.64   0.101    -.3431693    .0304049
       _cons |  -.0325485   .1621418    -0.20   0.841    -.3503406    .2852436
-------------+----------------------------------------------------------------
inflate      |
          x1 |   1.660403   .5006478     3.32   0.001     .6791514    2.641655
          x2 |  -1.165797    .345086    -3.38   0.001    -1.842153   -.4894406
       _cons |  -1.062106   .7093634    -1.50   0.134    -2.452433    .3282207
-------------+----------------------------------------------------------------
    /lnalpha |  -.2323215   .4678167    -0.50   0.619    -1.149225    .6845824
-------------+----------------------------------------------------------------
       alpha |   .7926912   .3708342                      .3168821    1.982944
------------------------------------------------------------------------------
```

### tnbreg (truncated NB2) / full e(V) / e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.77e-06**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：在 `sub_nb = df[df.y_nb>0]` 上运行。

Stata 命令：`tnbreg y_nb x1 x2`

```text

Fitting truncated Poisson model:

Iteration 0:  Log likelihood = -603.22358  
Iteration 1:  Log likelihood = -590.11294  
Iteration 2:  Log likelihood = -590.06993  
Iteration 3:  Log likelihood = -590.06992  

Fitting constant-only model:

Iteration 0:  Log likelihood = -636.71475  
Iteration 1:  Log likelihood = -618.56903  
Iteration 2:  Log likelihood = -610.18777  
Iteration 3:  Log likelihood = -609.56201  
Iteration 4:  Log likelihood = -608.12543  
Iteration 5:  Log likelihood = -608.04806  
Iteration 6:  Log likelihood =  -608.0478  
Iteration 7:  Log likelihood =  -608.0478  

Fitting full model:

Iteration 0:  Log likelihood = -576.17844  
Iteration 1:  Log likelihood = -567.14102  
Iteration 2:  Log likelihood = -565.40216  
Iteration 3:  Log likelihood = -565.37117  
Iteration 4:  Log likelihood = -565.37115  

Truncated negative binomial regression                  Number of obs =    365
Truncation point = 0                                    LR chi2(2)    =  85.35
Dispersion: mean                                        Prob > chi2   = 0.0000
Log likelihood = -565.37115                             Pseudo R2     = 0.0702

------------------------------------------------------------------------------
        y_nb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5937754   .0681475     8.71   0.000     .4602088    .7273419
          x2 |  -.2383031   .0618002    -3.86   0.000    -.3594294   -.1171769
       _cons |   .2712341   .0922535     2.94   0.003     .0904206    .4520476
-------------+----------------------------------------------------------------
    /lnalpha |  -.8399447   .2996665                      -1.42728   -.2526092
-------------+----------------------------------------------------------------
       alpha |   .4317344   .1293763                      .2399607    .7767714
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 49.40                Prob >= chibar2 = 0.000
```

### zip full e(V) / inflate / e() scalars / predict / fittedvalues

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**9.05e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：同命令覆盖 zip 多条。

Stata 命令：`zip y_zi x1 x2, inflate(x1 x2)`

```text

Fitting constant-only model:

Iteration 0:  Log likelihood = -733.50921  
Iteration 1:  Log likelihood = -682.15337  
Iteration 2:  Log likelihood = -652.90144  
Iteration 3:  Log likelihood = -651.55627  
Iteration 4:  Log likelihood = -651.55099  
Iteration 5:  Log likelihood = -651.55099  

Fitting full model:

Iteration 0:  Log likelihood = -651.55099  
Iteration 1:  Log likelihood = -644.09808  
Iteration 2:  Log likelihood =  -624.2255  
Iteration 3:  Log likelihood =  -623.8453  
Iteration 4:  Log likelihood = -623.84508  
Iteration 5:  Log likelihood = -623.84508  

Zero-inflated Poisson regression                        Number of obs =    600
Inflation model: logit                                  Nonzero obs   =    206
                                                        Zero obs      =    394
                                                        LR chi2(2)    =  55.41
Log likelihood = -623.8451                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
        y_zi | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_zi         |
          x1 |   .5054342   .0683265     7.40   0.000     .3715169    .6393516
          x2 |  -.3152555   .0597519    -5.28   0.000    -.4323671   -.1981439
       _cons |   .4151593   .0658204     6.31   0.000     .2861537    .5441648
-------------+----------------------------------------------------------------
inflate      |
          x1 |   .9981402   .2038689     4.90   0.000     .5985646    1.397716
          x2 |  -.8519349   .1701078    -5.01   0.000     -1.18534   -.5185297
       _cons |  -.0798347   .1719794    -0.46   0.642    -.4169082    .2572387
------------------------------------------------------------------------------
```

### nbreg (default=nb2) / e() scalars / /lnalpha+alpha / tight-tolerance refit

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.69e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`nbreg y_nb x1 x2`

```text

Fitting Poisson model:

Iteration 0:  Log likelihood = -987.55045  
Iteration 1:  Log likelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log likelihood = -1010.5383  
Iteration 1:  Log likelihood = -1010.5373  
Iteration 2:  Log likelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log likelihood = -949.22206  
Iteration 1:  Log likelihood = -932.20208  
Iteration 2:  Log likelihood = -930.39056  
Iteration 3:  Log likelihood = -930.38107  
Iteration 4:  Log likelihood = -930.38107  

Negative binomial regression                            Number of obs =    600
                                                        LR chi2(2)    = 160.31
Dispersion: mean                                        Prob > chi2   = 0.0000
Log likelihood = -930.38107                             Pseudo R2     = 0.0793

------------------------------------------------------------------------------
        y_nb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .608361   .0496591    12.25   0.000     .5110309     .705691
          x2 |  -.2303807   .0473022    -4.87   0.000    -.3230914     -.13767
       _cons |   .2330593   .0485691     4.80   0.000     .1378657    .3282529
-------------+----------------------------------------------------------------
    /lnalpha |   -.705915   .1558331                     -1.011342   -.4004877
-------------+----------------------------------------------------------------
       alpha |   .4936567   .0769281                      .3637304    .6699932
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 114.34               Prob >= chibar2 = 0.000
```

### nbreg, dispersion(constant) (NB1) / independent NB1 reference

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.38e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`nbreg y_nb x1 x2, dispersion(constant)`

```text

Fitting Poisson model:

Iteration 0:  Log likelihood = -987.55045  
Iteration 1:  Log likelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log likelihood = -1016.3102  
Iteration 1:  Log likelihood = -1010.8568  
Iteration 2:  Log likelihood = -1010.5376  
Iteration 3:  Log likelihood = -1010.5373  
Iteration 4:  Log likelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log likelihood = -1010.5373  
Iteration 1:  Log likelihood = -975.97573  
Iteration 2:  Log likelihood = -937.74572  
Iteration 3:  Log likelihood = -936.94949  
Iteration 4:  Log likelihood = -936.94651  
Iteration 5:  Log likelihood = -936.94651  

Negative binomial regression                            Number of obs =    600
                                                        LR chi2(2)    = 147.18
Dispersion: constant                                    Prob > chi2   = 0.0000
Log likelihood = -936.94651                             Pseudo R2     = 0.0728

------------------------------------------------------------------------------
        y_nb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5524559   .0442172    12.49   0.000     .4657918    .6391201
          x2 |  -.2135029   .0450405    -4.74   0.000    -.3017807   -.1252251
       _cons |   .2619665   .0506912     5.17   0.000     .1626134    .3613195
-------------+----------------------------------------------------------------
    /lndelta |  -.2037068   .1614197                     -.5200837      .11267
-------------+----------------------------------------------------------------
       delta |   .8157015   .1316703                      .5944708    1.119263
------------------------------------------------------------------------------
LR test of delta=0: chibar2(01) = 101.21               Prob >= chibar2 = 0.000
```

### nbreg vce(robust) / e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.69e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`nbreg y_nb x1 x2, vce(robust)`

```text

Fitting Poisson model:

Iteration 0:  Log pseudolikelihood = -987.55045  
Iteration 1:  Log pseudolikelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log pseudolikelihood = -1010.5383  
Iteration 1:  Log pseudolikelihood = -1010.5373  
Iteration 2:  Log pseudolikelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log pseudolikelihood = -949.22206  
Iteration 1:  Log pseudolikelihood = -932.20208  
Iteration 2:  Log pseudolikelihood = -930.39056  
Iteration 3:  Log pseudolikelihood = -930.38107  
Iteration 4:  Log pseudolikelihood = -930.38107  

Negative binomial regression                            Number of obs =    600
                                                        Wald chi2(2)  = 163.94
Dispersion: mean                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -930.38107                       Pseudo R2     = 0.0793

------------------------------------------------------------------------------
             |               Robust
        y_nb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .608361   .0501095    12.14   0.000     .5101482    .7065738
          x2 |  -.2303807   .0474666    -4.85   0.000    -.3234137   -.1373478
       _cons |   .2330593   .0481788     4.84   0.000     .1386306     .327488
-------------+----------------------------------------------------------------
    /lnalpha |   -.705915   .1485087                     -.9969866   -.4148433
-------------+----------------------------------------------------------------
       alpha |   .4936567   .0733123                      .3689897    .6604438
------------------------------------------------------------------------------
```

### nbreg vce(cluster g)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.69e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`nbreg y_nb x1 x2, vce(cluster g)`

```text

Fitting Poisson model:

Iteration 0:  Log pseudolikelihood = -987.55045  
Iteration 1:  Log pseudolikelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log pseudolikelihood = -1010.5383  
Iteration 1:  Log pseudolikelihood = -1010.5373  
Iteration 2:  Log pseudolikelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log pseudolikelihood = -949.22206  
Iteration 1:  Log pseudolikelihood = -932.20208  
Iteration 2:  Log pseudolikelihood = -930.39056  
Iteration 3:  Log pseudolikelihood = -930.38107  
Iteration 4:  Log pseudolikelihood = -930.38107  

Negative binomial regression                            Number of obs =    600
                                                        Wald chi2(2)  = 665.19
Dispersion: mean                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -930.38107                       Pseudo R2     = 0.0793

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
        y_nb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .608361   .0447438    13.60   0.000     .5206647    .6960572
          x2 |  -.2303807   .0419793    -5.49   0.000    -.3126586   -.1481029
       _cons |   .2330593   .0485982     4.80   0.000     .1378085    .3283101
-------------+----------------------------------------------------------------
    /lnalpha |   -.705915   .2016054                     -1.101054   -.3107756
-------------+----------------------------------------------------------------
       alpha |   .4936567   .0995239                      .3325203    .7328783
------------------------------------------------------------------------------
```

### zip vce(robust)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.16e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`zip y_zi x1 x2, inflate(x1 x2) vce(robust)`

```text

Fitting constant-only model:

Iteration 0:  Log pseudolikelihood = -733.50921  
Iteration 1:  Log pseudolikelihood = -682.15337  
Iteration 2:  Log pseudolikelihood = -652.90144  
Iteration 3:  Log pseudolikelihood = -651.55627  
Iteration 4:  Log pseudolikelihood = -651.55099  
Iteration 5:  Log pseudolikelihood = -651.55099  

Fitting full model:

Iteration 0:  Log pseudolikelihood = -651.55099  
Iteration 1:  Log pseudolikelihood = -644.09808  
Iteration 2:  Log pseudolikelihood =  -624.2255  
Iteration 3:  Log pseudolikelihood =  -623.8453  
Iteration 4:  Log pseudolikelihood = -623.84508  
Iteration 5:  Log pseudolikelihood = -623.84508  

Zero-inflated Poisson regression                        Number of obs =    600
Inflation model: logit                                  Nonzero obs   =    206
                                                        Zero obs      =    394
                                                        Wald chi2(2)  =  53.05
Log pseudolikelihood = -623.8451                        Prob > chi2   = 0.0000

------------------------------------------------------------------------------
             |               Robust
        y_zi | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_zi         |
          x1 |   .5054342   .0784107     6.45   0.000     .3517521    .6591164
          x2 |  -.3152555   .0613285    -5.14   0.000    -.4354571   -.1950539
       _cons |   .4151593   .0656634     6.32   0.000     .2864614    .5438571
-------------+----------------------------------------------------------------
inflate      |
          x1 |   .9981402   .2144559     4.65   0.000     .5778144    1.418466
          x2 |  -.8519349   .1717731    -4.96   0.000    -1.188604   -.5152658
       _cons |  -.0798347   .1768838    -0.45   0.652    -.4265207    .2668512
------------------------------------------------------------------------------
```

### logit with i.grpf factor

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.02e-07**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`logit yb x1 i.grpf`

```text

Iteration 0:  Log likelihood = -406.82929  
Iteration 1:  Log likelihood = -370.95834  
Iteration 2:  Log likelihood = -370.83886  
Iteration 3:  Log likelihood = -370.83885  

Logistic regression                                     Number of obs =    600
                                                        LR chi2(3)    =  71.98
                                                        Prob > chi2   = 0.0000
Log likelihood = -370.83885                             Pseudo R2     = 0.0885

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7634879   .1004962     7.60   0.000      .566519    .9604568
             |
        grpf |
          1  |    .146785   .2206493     0.67   0.506    -.2856796    .5792497
          2  |   .3027694   .2102875     1.44   0.150    -.1093866    .7149253
             |
       _cons |   .2655204   .1497347     1.77   0.076    -.0279542     .558995
------------------------------------------------------------------------------
```

### ologit fittedvalues / full e(V)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**6.06e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`ologit ycat x1 x2`

```text

Iteration 0:  Log likelihood = -817.68874  
Iteration 1:  Log likelihood =  -770.4877  
Iteration 2:  Log likelihood = -770.01636  
Iteration 3:  Log likelihood = -770.01585  
Iteration 4:  Log likelihood = -770.01585  

Ordered logistic regression                             Number of obs =    600
                                                        LR chi2(2)    =  95.35
                                                        Prob > chi2   = 0.0000
Log likelihood = -770.01585                             Pseudo R2     = 0.0583

------------------------------------------------------------------------------
        ycat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6216956   .0791216     7.86   0.000     .4666202    .7767711
          x2 |  -.4752768   .0762872    -6.23   0.000     -.624797   -.3257566
-------------+----------------------------------------------------------------
       /cut1 |  -1.189224   .0987852                     -1.382839   -.9956086
       /cut2 |   .2782635   .0864519                      .1088209    .4477062
       /cut3 |   1.769852   .1162155                      1.542074     1.99763
------------------------------------------------------------------------------
```

### ztp predict,n / ztp / vce(robust)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**4.73e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：在 `sub_nb` 上运行。

Stata 命令：`ztp y_nb x1 x2`

```text

Iteration 0:  Log likelihood = -603.22358  
Iteration 1:  Log likelihood = -590.11294  
Iteration 2:  Log likelihood = -590.06993  
Iteration 3:  Log likelihood = -590.06992  

Zero-truncated Poisson regression                       Number of obs =    365
                                                        LR chi2(2)    = 175.62
                                                        Prob > chi2   = 0.0000
Log likelihood = -590.06992                             Pseudo R2     = 0.1295

------------------------------------------------------------------------------
        y_nb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5182007    .043684    11.86   0.000     .4325816    .6038197
          x2 |  -.2229752   .0426583    -5.23   0.000    -.3065839   -.1393665
       _cons |   .4909491   .0530566     9.25   0.000       .38696    .5949381
------------------------------------------------------------------------------
```

### ztp vce(robust)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.60e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`ztp y_nb x1 x2, vce(robust)`

```text

Iteration 0:  Log pseudolikelihood = -603.22358  
Iteration 1:  Log pseudolikelihood = -590.11294  
Iteration 2:  Log pseudolikelihood = -590.06993  
Iteration 3:  Log pseudolikelihood = -590.06992  

Zero-truncated Poisson regression                       Number of obs =    365
                                                        Wald chi2(2)  =  86.50
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -590.06992                       Pseudo R2     = 0.1295

------------------------------------------------------------------------------
             |               Robust
        y_nb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5182007   .0573127     9.04   0.000     .4058699    .6305314
          x2 |  -.2229752   .0576792    -3.87   0.000    -.3360244    -.109926
       _cons |   .4909491   .0621708     7.90   0.000     .3690965    .6128017
------------------------------------------------------------------------------
```

### poisson (default)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.91e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`poisson y_c x1 x2`

```text

Iteration 0:  Log likelihood = -871.58601  
Iteration 1:  Log likelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        LR chi2(2)    = 271.91
                                                        Prob > chi2   = 0.0000
Log likelihood = -871.58601                             Pseudo R2     = 0.1349

------------------------------------------------------------------------------
         y_c | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0334119    14.06   0.000     .4042308    .5352029
          x2 |  -.3079105   .0343781    -8.96   0.000    -.3752903   -.2405307
       _cons |   .3169119   .0367576     8.62   0.000     .2448683    .3889556
------------------------------------------------------------------------------
```

### poisson vce(robust) / e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.91e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`poisson y_c x1 x2, vce(robust)`

```text

Iteration 0:  Log pseudolikelihood = -871.58601  
Iteration 1:  Log pseudolikelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        Wald chi2(2)  = 295.93
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -871.58601                       Pseudo R2     = 0.1349

------------------------------------------------------------------------------
             |               Robust
         y_c | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0317113    14.81   0.000     .4075638    .5318699
          x2 |  -.3079105   .0321945    -9.56   0.000    -.3710105   -.2448105
       _cons |   .3169119   .0351285     9.02   0.000     .2480613    .3857626
------------------------------------------------------------------------------
```

### poisson vce(cluster g)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.91e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`poisson y_c x1 x2, vce(cluster g)`

```text

Iteration 0:  Log pseudolikelihood = -871.58601  
Iteration 1:  Log pseudolikelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        Wald chi2(2)  = 377.84
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -871.58601                       Pseudo R2     = 0.1349

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
         y_c | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0325365    14.44   0.000     .4059464    .5334873
          x2 |  -.3079105    .041462    -7.43   0.000    -.3891746   -.2266464
       _cons |   .3169119   .0425143     7.45   0.000     .2335853    .4002385
------------------------------------------------------------------------------
```

### poisson predict, n

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**2.41e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`poisson y_c x1 x2`

```text

Iteration 0:  Log likelihood = -871.58601  
Iteration 1:  Log likelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        LR chi2(2)    = 271.91
                                                        Prob > chi2   = 0.0000
Log likelihood = -871.58601                             Pseudo R2     = 0.1349

------------------------------------------------------------------------------
         y_c | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0334119    14.06   0.000     .4042308    .5352029
          x2 |  -.3079105   .0343781    -8.96   0.000    -.3752903   -.2405307
       _cons |   .3169119   .0367576     8.62   0.000     .2448683    .3889556
------------------------------------------------------------------------------
```

Stata 命令：`predict double pn, n`

```text

```

Stata 命令：`summarize pn`（展示 predict 生成的 `pn` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
          pn |        600    1.563333    .8931759   .2747058   6.224384
```

### oprobit (4 categories) / full e(V) / cut covariance [diagnostic]

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.79e-08**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`oprobit ycat x1 x2`

```text

Iteration 0:  Log likelihood = -817.68874  
Iteration 1:  Log likelihood = -769.83789  
Iteration 2:  Log likelihood = -769.77263  
Iteration 3:  Log likelihood = -769.77263  

Ordered probit regression                               Number of obs =    600
                                                        LR chi2(2)    =  95.83
                                                        Prob > chi2   = 0.0000
Log likelihood = -769.77263                             Pseudo R2     = 0.0586

------------------------------------------------------------------------------
        ycat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3686117   .0465179     7.92   0.000     .2774383    .4597852
          x2 |   -.284483   .0451139    -6.31   0.000    -.3729046   -.1960614
-------------+----------------------------------------------------------------
       /cut1 |  -.7141543   .0575797                     -.8270085   -.6013002
       /cut2 |   .1735209   .0531006                      .0694456    .2775962
       /cut3 |   1.053939   .0644726                      .9275751    1.180303
------------------------------------------------------------------------------
```

### e(chi2) LR->Wald switch under vce(robust)/vce(cluster)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.59e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）
- 说明：汇总行，包含 5 条命令。

Stata 命令：`logit yb x1 x2, vce(robust)`

```text

Iteration 0:  Log pseudolikelihood = -406.82929  
Iteration 1:  Log pseudolikelihood = -362.43657  
Iteration 2:  Log pseudolikelihood = -362.22029  
Iteration 3:  Log pseudolikelihood = -362.22023  
Iteration 4:  Log pseudolikelihood = -362.22023  

Logistic regression                                     Number of obs =    600
                                                        Wald chi2(2)  =  76.95
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -362.22023                       Pseudo R2     = 0.1097

------------------------------------------------------------------------------
             |               Robust
          yb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8083598   .0998991     8.09   0.000     .6125612    1.004159
          x2 |  -.3873511   .0912876    -4.24   0.000    -.5662715   -.2084308
       _cons |   .4372318   .0906761     4.82   0.000     .2595099    .6149537
------------------------------------------------------------------------------
```

Stata 命令：`logit yb x1 x2, vce(cluster g)`

```text

Iteration 0:  Log pseudolikelihood = -406.82929  
Iteration 1:  Log pseudolikelihood = -362.43657  
Iteration 2:  Log pseudolikelihood = -362.22029  
Iteration 3:  Log pseudolikelihood = -362.22023  
Iteration 4:  Log pseudolikelihood = -362.22023  

Logistic regression                                     Number of obs =    600
                                                        Wald chi2(2)  =  65.01
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -362.22023                       Pseudo R2     = 0.1097

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
          yb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8083598    .104388     7.74   0.000     .6037631    1.012957
          x2 |  -.3873511    .098505    -3.93   0.000    -.5804174   -.1942849
       _cons |   .4372318   .0723998     6.04   0.000     .2953309    .5791328
------------------------------------------------------------------------------
```

Stata 命令：`poisson y_c x1 x2, vce(robust)`

```text

Iteration 0:  Log pseudolikelihood = -871.58601  
Iteration 1:  Log pseudolikelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        Wald chi2(2)  = 295.93
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -871.58601                       Pseudo R2     = 0.1349

------------------------------------------------------------------------------
             |               Robust
         y_c | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0317113    14.81   0.000     .4075638    .5318699
          x2 |  -.3079105   .0321945    -9.56   0.000    -.3710105   -.2448105
       _cons |   .3169119   .0351285     9.02   0.000     .2480613    .3857626
------------------------------------------------------------------------------
```

Stata 命令：`poisson y_c x1 x2, vce(cluster g)`

```text

Iteration 0:  Log pseudolikelihood = -871.58601  
Iteration 1:  Log pseudolikelihood = -871.58601  

Poisson regression                                      Number of obs =    600
                                                        Wald chi2(2)  = 377.84
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -871.58601                       Pseudo R2     = 0.1349

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
         y_c | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4697168   .0325365    14.44   0.000     .4059464    .5334873
          x2 |  -.3079105    .041462    -7.43   0.000    -.3891746   -.2266464
       _cons |   .3169119   .0425143     7.45   0.000     .2335853    .4002385
------------------------------------------------------------------------------
```

Stata 命令：`nbreg y_nb x1 x2, vce(robust)`

```text

Fitting Poisson model:

Iteration 0:  Log pseudolikelihood = -987.55045  
Iteration 1:  Log pseudolikelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log pseudolikelihood = -1010.5383  
Iteration 1:  Log pseudolikelihood = -1010.5373  
Iteration 2:  Log pseudolikelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log pseudolikelihood = -949.22206  
Iteration 1:  Log pseudolikelihood = -932.20208  
Iteration 2:  Log pseudolikelihood = -930.39056  
Iteration 3:  Log pseudolikelihood = -930.38107  
Iteration 4:  Log pseudolikelihood = -930.38107  

Negative binomial regression                            Number of obs =    600
                                                        Wald chi2(2)  = 163.94
Dispersion: mean                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -930.38107                       Pseudo R2     = 0.0793

------------------------------------------------------------------------------
             |               Robust
        y_nb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .608361   .0501095    12.14   0.000     .5101482    .7065738
          x2 |  -.2303807   .0474666    -4.85   0.000    -.3234137   -.1373478
       _cons |   .2330593   .0481788     4.84   0.000     .1386306     .327488
-------------+----------------------------------------------------------------
    /lnalpha |   -.705915   .1485087                     -.9969866   -.4148433
-------------+----------------------------------------------------------------
       alpha |   .4936567   .0733123                      .3689897    .6604438
------------------------------------------------------------------------------
```

### probit (default) / e() scalars / converged b / vce(cluster g)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.79e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`probit yb x1 x2`

```text

Iteration 0:  Log likelihood = -406.82929  
Iteration 1:  Log likelihood = -362.05751  
Iteration 2:  Log likelihood = -362.01785  
Iteration 3:  Log likelihood = -362.01785  

Probit regression                                       Number of obs =    600
                                                        LR chi2(2)    =  89.62
                                                        Prob > chi2   = 0.0000
Log likelihood = -362.01785                             Pseudo R2     = 0.1101

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4936586   .0597988     8.26   0.000      .376455    .6108622
          x2 |  -.2361363   .0541287    -4.36   0.000    -.3422265    -.130046
       _cons |   .2666293   .0546476     4.88   0.000      .159522    .3737366
------------------------------------------------------------------------------
```

Stata 命令：`probit yb x1 x2, vce(cluster g)`

```text

Iteration 0:  Log pseudolikelihood = -406.82929  
Iteration 1:  Log pseudolikelihood = -362.05751  
Iteration 2:  Log pseudolikelihood = -362.01785  
Iteration 3:  Log pseudolikelihood = -362.01785  

Probit regression                                       Number of obs =    600
                                                        Wald chi2(2)  =  68.25
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -362.01785                       Pseudo R2     = 0.1101

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
          yb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4936586   .0621255     7.95   0.000     .3718947    .6154224
          x2 |  -.2361363   .0592765    -3.98   0.000    -.3523161   -.1199565
       _cons |   .2666293   .0437001     6.10   0.000     .1809786      .35228
------------------------------------------------------------------------------
```

### zip predict,n / fittedvalues

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.09e-09**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`zip y_zi x1 x2, inflate(x1 x2)`

```text

Fitting constant-only model:

Iteration 0:  Log likelihood = -733.50921  
Iteration 1:  Log likelihood = -682.15337  
Iteration 2:  Log likelihood = -652.90144  
Iteration 3:  Log likelihood = -651.55627  
Iteration 4:  Log likelihood = -651.55099  
Iteration 5:  Log likelihood = -651.55099  

Fitting full model:

Iteration 0:  Log likelihood = -651.55099  
Iteration 1:  Log likelihood = -644.09808  
Iteration 2:  Log likelihood =  -624.2255  
Iteration 3:  Log likelihood =  -623.8453  
Iteration 4:  Log likelihood = -623.84508  
Iteration 5:  Log likelihood = -623.84508  

Zero-inflated Poisson regression                        Number of obs =    600
Inflation model: logit                                  Nonzero obs   =    206
                                                        Zero obs      =    394
                                                        LR chi2(2)    =  55.41
Log likelihood = -623.8451                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
        y_zi | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y_zi         |
          x1 |   .5054342   .0683265     7.40   0.000     .3715169    .6393516
          x2 |  -.3152555   .0597519    -5.28   0.000    -.4323671   -.1981439
       _cons |   .4151593   .0658204     6.31   0.000     .2861537    .5441648
-------------+----------------------------------------------------------------
inflate      |
          x1 |   .9981402   .2038689     4.90   0.000     .5985646    1.397716
          x2 |  -.8519349   .1701078    -5.01   0.000     -1.18534   -.5185297
       _cons |  -.0798347   .1719794    -0.46   0.642    -.4169082    .2572387
------------------------------------------------------------------------------
```

Stata 命令：`predict double zn, n`

```text

```

Stata 命令：`summarize zn`（展示 predict 生成的 `zn` 的真实数值）

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
          zn |        600    .6748591    .1320229   .2380075   .9660578
```

### logit (default) / e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.63e-10**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`logit yb x1 x2`

```text

Iteration 0:  Log likelihood = -406.82929  
Iteration 1:  Log likelihood = -362.43657  
Iteration 2:  Log likelihood = -362.22029  
Iteration 3:  Log likelihood = -362.22023  
Iteration 4:  Log likelihood = -362.22023  

Logistic regression                                     Number of obs =    600
                                                        LR chi2(2)    =  89.22
                                                        Prob > chi2   = 0.0000
Log likelihood = -362.22023                             Pseudo R2     = 0.1097

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8083598   .1021848     7.91   0.000     .6080813    1.008638
          x2 |  -.3873511   .0901143    -4.30   0.000    -.5639718   -.2107304
       _cons |   .4372318     .09078     4.82   0.000     .2593062    .6151574
------------------------------------------------------------------------------
```

### logit vce(cluster g) e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**3.24e-10**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`logit yb x1 x2, vce(cluster g)`

```text

Iteration 0:  Log pseudolikelihood = -406.82929  
Iteration 1:  Log pseudolikelihood = -362.43657  
Iteration 2:  Log pseudolikelihood = -362.22029  
Iteration 3:  Log pseudolikelihood = -362.22023  
Iteration 4:  Log pseudolikelihood = -362.22023  

Logistic regression                                     Number of obs =    600
                                                        Wald chi2(2)  =  65.01
                                                        Prob > chi2   = 0.0000
Log pseudolikelihood = -362.22023                       Pseudo R2     = 0.1097

                                     (Std. err. adjusted for 10 clusters in g)
------------------------------------------------------------------------------
             |               Robust
          yb | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8083598    .104388     7.74   0.000     .6037631    1.012957
          x2 |  -.3873511    .098505    -3.93   0.000    -.5804174   -.1942849
       _cons |   .4372318   .0723998     6.04   0.000     .2953309    .5791328
------------------------------------------------------------------------------
```

### logit subset (if x1 > 0)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**1.32e-10**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`logit yb x1 x2 if x1 > 0`

```text

Iteration 0:  Log likelihood = -170.81076  
Iteration 1:  Log likelihood = -158.92314  
Iteration 2:  Log likelihood = -158.56266  
Iteration 3:  Log likelihood =  -158.5623  
Iteration 4:  Log likelihood =  -158.5623  

Logistic regression                                     Number of obs =    290
                                                        LR chi2(2)    =  24.50
                                                        Prob > chi2   = 0.0000
Log likelihood = -158.5623                              Pseudo R2     = 0.0717

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8870639   .2819633     3.15   0.002     .3344261    1.439702
          x2 |  -.5115812   .1476939    -3.46   0.001    -.8010559   -.2221065
       _cons |   .3947406    .231211     1.71   0.088    -.0584245    .8479058
------------------------------------------------------------------------------
```

### ologit full e(V)

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.56e-11**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`ologit ycat x1 x2`

```text

Iteration 0:  Log likelihood = -817.68874  
Iteration 1:  Log likelihood =  -770.4877  
Iteration 2:  Log likelihood = -770.01636  
Iteration 3:  Log likelihood = -770.01585  
Iteration 4:  Log likelihood = -770.01585  

Ordered logistic regression                             Number of obs =    600
                                                        LR chi2(2)    =  95.35
                                                        Prob > chi2   = 0.0000
Log likelihood = -770.01585                             Pseudo R2     = 0.0583

------------------------------------------------------------------------------
        ycat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6216956   .0791216     7.86   0.000     .4666202    .7767711
          x2 |  -.4752768   .0762872    -6.23   0.000     -.624797   -.3257566
-------------+----------------------------------------------------------------
       /cut1 |  -1.189224   .0987852                     -1.382839   -.9956086
       /cut2 |   .2782635   .0864519                      .1088209    .4477062
       /cut3 |   1.769852   .1162155                      1.542074     1.99763
------------------------------------------------------------------------------
```

### nbreg e() scalars

- 记录差异（相对差，来自 `REPORT_DIFF_GT_1E-11.md`）：**5.99e-11**
- 使用数据：见顶部重建方法（本条执行前已 `st.send` 该数据框）

Stata 命令：`nbreg y_nb x1 x2`

```text

Fitting Poisson model:

Iteration 0:  Log likelihood = -987.55045  
Iteration 1:  Log likelihood = -987.55045  

Fitting constant-only model:

Iteration 0:  Log likelihood = -1010.5383  
Iteration 1:  Log likelihood = -1010.5373  
Iteration 2:  Log likelihood = -1010.5373  

Fitting full model:

Iteration 0:  Log likelihood = -949.22206  
Iteration 1:  Log likelihood = -932.20208  
Iteration 2:  Log likelihood = -930.39056  
Iteration 3:  Log likelihood = -930.38107  
Iteration 4:  Log likelihood = -930.38107  

Negative binomial regression                            Number of obs =    600
                                                        LR chi2(2)    = 160.31
Dispersion: mean                                        Prob > chi2   = 0.0000
Log likelihood = -930.38107                             Pseudo R2     = 0.0793

------------------------------------------------------------------------------
        y_nb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .608361   .0496591    12.25   0.000     .5110309     .705691
          x2 |  -.2303807   .0473022    -4.87   0.000    -.3230914     -.13767
       _cons |   .2330593   .0485691     4.80   0.000     .1378657    .3282529
-------------+----------------------------------------------------------------
    /lnalpha |   -.705915   .1558331                     -1.011342   -.4004877
-------------+----------------------------------------------------------------
       alpha |   .4936567   .0769281                      .3637304    .6699932
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 114.34               Prob >= chibar2 = 0.000
```
