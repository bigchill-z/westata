# `teffects psmatch` 三个未实现命令 —— 完整 Stata 命令与运行结果

> 数据：`D:\DeskBox\文件夹\计量经济学\python实现\data`
> 引擎：StataNow 19.5 (MP)，batch 模式
> 日期：2026-12-06

本文件给出**当前 westata 尚未实现**的三项功能的**完整可运行 Stata 命令**与**逐字运行结果**：

1. `vce(iid)`
2. `tmodel(probit)` 的方差
3. `tmodel(hetprobit)` 的方差

---

## 0. 使用的数据

| 文件 | 内容 |
|---|---|
| `nsw_dw.dta` | 445 观测（185 处理组 / 260 对照组），Dehejia–Wahba NSW 实验数据 |
| `cps_controls.dta` | CPS 对照组（用于大样本合并） |

协变量：`age education black hispanic married nodegree re74 re75`

---

## 1. `vce(iid)`

### 1.1 完整命令

```stata
use "D:/DeskBox/文件夹/计量经济学/python实现/data/nsw_dw.dta", clear

* --- 三个估计量 × 两种 vce ---
foreach est in ate atet atc {
    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75), `est' vce(iid)
    matrix b = e(b)
    matrix V = e(V)
    di "`est' vce(iid)     b = " %12.6f b[1,1] "   se = " %12.6f sqrt(V[1,1]) ///
       "   var = " %18.6f V[1,1]

    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75), `est' vce(robust, nn(2))
    matrix b2 = e(b)
    matrix V2 = e(V)
    di "`est' vce(robust)  b = " %12.6f b2[1,1] "   se = " %12.6f sqrt(V2[1,1]) ///
       "   var = " %18.6f V2[1,1]

    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75), `est' vce(robust, nn(2)) nocorrection
    matrix b3 = e(b)
    matrix V3 = e(V)
    di "`est' rob nocorr    b = " %12.6f b3[1,1] "   se = " %12.6f sqrt(V3[1,1]) ///
       "   var = " %18.6f V3[1,1]
}
```

### 1.2 运行结果

```
ate  vce(iid)      b =  1993.288015   se =   732.538528   var =      536612.694699
ate  vce(robust)   b =  1993.288015   se =   740.880684   var =      548904.187987
ate  rob nocorr    b =  1993.288015   se =   747.583372   var =      558880.897614
atet vce(iid)      b =  2639.864555   se =   811.566240   var =      658639.761720
atet vce(robust)   b =  2639.864555   se =   714.775825   var =      510904.480214
atet rob nocorr    b =  2639.864555   se =   720.032790   var =      518447.218877
atc  vce(iid)      b =  1533.223938   se =   851.494579   var =      725043.017273
atc  vce(robust)   b =  1533.223938   se =   903.465740   var =      816250.342488
atc  rob nocorr    b =  1533.223938   se =   905.362198   var =      819680.709554
```

### 1.3 `vce(iid)` 也接受 `nn()`（重要）

```stata
use ".../nsw_dw.dta", clear
teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), atet vce(iid) nn(2)
```

```
Treatment-effects estimation                   Number of obs      =        445
Estimator      : propensity-score matching     Matches: requested =          2
Outcome model  : matching                                     min =          2
Treatment model: logit                                        max =          8
------------------------------------------------------------------------------
        re78 | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |    2491.86   767.6666     3.25   0.001     987.2613    3996.459
------------------------------------------------------------------------------
```

网格（`vce(iid) nn(#)`）：

| estimand | `nn=1` | `nn=2` | `nn=3` |
|---|---|---|---|
| `ate` | 536612.694699 | 444212.271597 | 450447.214582 |
| `atet` | 658639.761720 | 589311.986348 | 608704.532854 |
| `atc` | 725043.017273 | 481472.001487 | 468696.951352 |

> **注**：`vce(iid)` 与 `nocorrection` 同时使用时结果完全相同——修正项只存在于 robust 分支。

### 1.4 大样本：`nsw_dw` + `cps_controls`

```stata
use ".../nsw_dw.dta", clear
keep if treat == 1
append using ".../cps_controls.dta"
display _N          // 16177

teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), atet vce(iid)
```

```
there are 3233 propensity scores less than 1.00e-05
treatment overlap assumption has been violated; use the osample() option to identify the observations
r(459);
```

加 `pstolerance(0)` 后可以估计：

```stata
teffects psmatch (re78) (treat age education black hispanic ///
    married nodegree re74 re75), atet vce(iid) pstolerance(0)
```

```
atet vce(iid)  b =    1793.965770  se =   802.999421  var =        644808.069490
atet vce(rob)  b =    1793.965770  se =   751.899473  var =        565352.816854
```

---

## 2. `tmodel(probit)` 的方差

### 2.1 完整命令

```stata
use ".../nsw_dw.dta", clear

foreach est in ate atet atc {
    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75, probit), `est' vce(robust, nn(2))
    matrix b = e(b)
    matrix V = e(V)
    di "`est' probit rob     b = " %12.6f b[1,1] "   se = " %12.6f sqrt(V[1,1]) ///
       "   var = " %18.6f V[1,1]

    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75, probit), `est' vce(robust, nn(2)) nocorrection
    matrix b2 = e(b)
    matrix V2 = e(V)
    di "`est' probit nocorr  b = " %12.6f b2[1,1] "   se = " %12.6f sqrt(V2[1,1]) ///
       "   var = " %18.6f V2[1,1]
}
```

### 2.2 运行结果

```
ate  probit rob     b =  2080.144636   se =   794.125542   var =      630635.376582
ate  probit nocorr  b =  2080.144636   se =   802.167283   var =      643472.349331
atet probit rob     b =  2616.757819   se =   705.184519   var =      497285.205221
atet probit nocorr  b =  2616.757819   se =   716.202263   var =      512945.681214
atc  probit rob     b =  1698.323718   se =   984.683404   var =      969601.405598
atc  probit nocorr  b =  1698.323718   se =   988.524227   var =      977180.148033
```

---

## 3. `tmodel(hetprobit)` 的方差

### 3.1 完整命令

```stata
use ".../nsw_dw.dta", clear

foreach est in ate atet atc {
    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75, hetprobit(age education)), ///
        `est' vce(robust, nn(2))
    matrix b = e(b)
    matrix V = e(V)
    di "`est' hetprobit rob  b = " %12.6f b[1,1] "   se = " %12.6f sqrt(V[1,1]) ///
       "   var = " %18.6f V[1,1]

    quietly teffects psmatch (re78) (treat age education black hispanic ///
        married nodegree re74 re75, hetprobit(age education)), ///
        `est' vce(robust, nn(2)) nocorrection
    matrix b2 = e(b)
    matrix V2 = e(V)
    di "`est' hetprobit noc  b = " %12.6f b2[1,1] "   se = " %12.6f sqrt(V2[1,1]) ///
       "   var = " %18.6f V2[1,1]
}
```

### 3.2 运行结果

```
ate  hetprobit rob  b =  1017.673199   se =   674.715844   var =      455241.470096
ate  hetprobit noc  b =  1017.673199   se =   674.715844   var =      455241.470096
atet hetprobit rob  b =  1096.977494   se = 14613.337112   var =   213549621.554631
atet hetprobit noc  b =  1096.977494   se =   859.017481   var =      737911.033108
atc  hetprobit rob  b =   961.245143   se = 12238.711545   var =   149786060.275499
atc  hetprobit noc  b =   961.245143   se =   658.823598   var =      434048.533800
```

> **注意**：`hetprobit` 在 ATET/ATCC 上的 robust 标准误异常巨大（14613 / 12239），
> 因为异方差方程在 nsw_dw 上产生了近奇异的得分。这是 Stata 的真实输出，不是我方实现的问题。

---

## 4. 对照：westata 当前的实现状态

| 项 | Stata | westata | 状态 |
|---|---|---|---|
| `ate/atet/atc` 点估计（logit） | 见上 | **精确** | ✅ |
| robust 分支（三估计量） | 见上 | **精确**（≤4.5e-10） | ✅ |
| `vce(iid)` | 见 §1.2 | **未实现**（显式拒绝） | ❌ |
| `probit` 点估计 | 2080.14 / 2616.76 / 1698.32 | **精确** | ✅ |
| `probit` 方差 | 见 §2.2 | `+0.0086%` | ⚠️ 未验证 |
| `hetprobit` 点估计 | 1017.67 / 1096.98 / 961.25 | **精确** | ✅ |
| `hetprobit` 方差 | 见 §3.2 | **未实现**（显式拒绝） | ❌ |

---

## 5. 一并修正的一项错误结论

早期我曾记录「`vce(iid)` 拒绝 `nn()`，只有默认一种配置」。**这是错的**：

- 当时的判断基于 `capture` 之后读取 `c(rc)`；
- `c(rc)` 是**系统值**，会被后续命令重置，不是命令本身的返回码；
- 正确的判据是 `_rc`，或直接去掉 `capture` 看 Stata 输出。

本节 §1.3 给出了 `vce(iid) nn(2)` 的正常输出（`b 2491.86, se 767.6666`）。
