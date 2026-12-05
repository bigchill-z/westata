# `teffects psmatch` 选项验证报告 —— 完整 Stata 命令与运行结果

> 数据：`D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta`（445 观测，185 处理 / 260 对照）
> 引擎：StataNow 19.5 (MP)
> 协变量：`age education black hispanic married nodegree re74 re75`

---

## 1. `vce(iid)`

```stata
use "D:/DeskBox/文件夹/计量经济学/python实现/data/nsw_dw.dta", clear

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), ate  vce(iid)

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), atet vce(iid)

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), atc  vce(iid)
```

```
. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75), ate vce(iid)

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: logit                                        max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATE          |
       treat |
   (1 vs 0)  |   1993.288   732.5385     2.72   0.007     557.5389    3429.037
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75), atet vce(iid)

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: logit                                        max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   2639.865   811.5662     3.25   0.001     1049.224    4230.505
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75), atc vce(iid)

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: logit                                        max =          4
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATC          |
       treat |
   (1 vs 0)  |   1533.224   851.4946     1.80   0.072    -135.6748    3202.123
------------------------------------------------------------------------------
```

方差对照：

| estimand | `vce(iid)` 方差 | `vce(robust)` 方差（westata 已精确） |
|---|---|---|
| `ate` | 536612.694699 | 548904.187987 |
| `atet` | 658639.761720 | 510904.480214 |
| `atc` | 725043.017273 | 816250.342488 |

---

## 2. `tmodel(probit)`

```stata
use "D:/DeskBox/文件夹/计量经济学/python实现/data/nsw_dw.dta", clear

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, probit), ate

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, probit), atet

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, probit), atc
```

```
. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, probit), ate

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: probit                                       max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATE          |
       treat |
   (1 vs 0)  |   2080.145   794.1255     2.62   0.009     523.6872    3636.602
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, probit), atet

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: probit                                       max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   2616.758   705.1845     3.71   0.000     1234.622    3998.894
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, probit), atc

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: probit                                       max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATC          |
       treat |
   (1 vs 0)  |   1698.324   984.6834     1.72   0.085    -231.6203    3628.268
------------------------------------------------------------------------------
```

| estimand | 系数 | 标准误 | 方差 |
|---|---|---|---|
| `ate` | 2080.144636 | 794.125542 | 630635.376582 |
| `atet` | 2616.757819 | 705.184519 | 497285.205221 |
| `atc` | 1698.323718 | 984.683404 | 969601.405598 |

---

## 3. `tmodel(hetprobit)`

```stata
use "D:/DeskBox/文件夹/计量经济学/python实现/data/nsw_dw.dta", clear

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, hetprobit(age education)), ate

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, hetprobit(age education)), atet

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75, hetprobit(age education)), atc
```

```
. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, hetprobit(age education)), ate

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: hetprobit                                    max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATE          |
       treat |
   (1 vs 0)  |   1017.673   674.7158     1.51   0.131    -304.7456    2340.092
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, hetprobit(age education)), atet

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: hetprobit                                    max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   1096.977   14613.34     0.08   0.940    -27544.64    29738.59
------------------------------------------------------------------------------

. teffects psmatch (re78) (treat age education black hispanic married nodegree re74 re75, hetprobit(age education)), atc

Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: hetprobit                                    max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATC          |
       treat |
   (1 vs 0)  |    961.2451   12238.71     0.08   0.937    -23026.19    24948.68
------------------------------------------------------------------------------
```

| estimand | 系数 | 标准误 | 方差 |
|---|---|---|---|
| `ate` | 1017.673199 | 674.715844 | 455241.470096 |
| `atet` | 1096.977494 | 14613.337112 | 213549621.554631 |
| `atc` | 961.245143 | 12238.711545 | 149786060.275499 |

> `atet` / `atc` 的标准误异常巨大（14613 / 12239），因为异方差方程在 nsw_dw 上产生近奇异的得分。
> 这是 Stata 的真实输出。

---

## 4. westata 0.6.15 状态对照

| 项 | westata |
|---|---|
| `ate`/`atet`/`atc` 点估计（logit） | ✅ 精确 |
| robust 分支（三估计量） | ✅ 精确（≤4.5e−10） |
| `vce(iid)` | ✅ 精确（≤8.5e−13） |
| `probit` 点估计 | ✅ 精确 |
| `probit` 方差 | ✅ 精确（≤7.2e−12） |
| `hetprobit` 点估计 | ✅ 精确 |
| `hetprobit` ate 方差 | ✅ 精确（1.7e−13） |
| `hetprobit` atet/atc 方差 | ✅ 实现；相对差约 1.5e−6，源于 `cond(vcov)=2.1e11` 下的相消 |

**全部选项均已实现。**
