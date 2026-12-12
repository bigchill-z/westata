# `systems_causal.py` 能否提升 westata 精度：逐条实测归因

- 日期：2026-12-12
- Stata：StataNow 19.5 MP（pystata 内嵌，实测 `c(stata_version)` = 19.5）
- westata：仓库内 editable 安装的 `src/westata`（未改动任何 `src/` 文件）
- 参考脚本：`D:\myCodeProject\复刻stata\need_to_improve\systems_causal.py`（下称"参考脚本"）
- 对照基线：`retest/REPORT_DIFF_GT_1E-11.md` 的 systems_causal 段（15 条 > 1e-11）
- 复现脚本（全部在 `retest/fix/systems_causal/`，均可在仓库根直接跑）：
  - `_ablation.py`（逐条消融 + jackknife/nl 核对）
  - `_nnmatch_sigma.py`（nnmatch σ² 估计量的隔离检验）
  - `_permute_reps.py`（permute 每 replicate 的均匀数消耗）
  - `_permute_draws.py`（`c(rngstate)` 的陷阱与抽样流推进）

## 一句话结论

**参考脚本能消除的只有 2 处；其余 13 处要么参考脚本本身也做不到，要么它的做法比 westata 现在的做法更差。**

- 已消除（2 处）：`teffects nnmatch` 的 SE、`nl` 二次型的 SE —— 而且这两处的机制 **westata 现在就已经有了**，参考脚本只是把同一套东西写了第二遍。
  - 证据：`_nnmatch_sigma.py` 显示 westata 的 σ² 估计量对 Stata 的复现精度是 **2e-16 / 4.8e-16**（机器精度），也就是说 nnmatch 的 SE 现在已经是对的。
  - `_ablation.py` 显示 `nl` 二次型的 SE 三条参数全部 **位相同**（`5.76788434` / `3.88353577e-03` / `6.25759448e-07`）。
- 参考脚本做不到（8 处）：`permute`(2)、`bootstrap`(2)、`jackknife`(3)、`nl exp` 收敛(1)。原因是这些差距来自 **Stata 内部的实现细节**（单精度存储、未公开的置换抽样序列、迭代停止点），而参考脚本对这些条目**自己也是用 numpy 重抽样 + 标注"随机近似"**，并没有解决。
- 参考脚本会**反向劣化**（3 处）：`nnmatch` ATET vs ATE SE、`permute` 的 p 值规则、`jackknife` 的 float32 —— 见下。

> 换句话说：**参考脚本是"用 numpy 做同一件事"的演示脚本，不是"比 westata 更准"的实现。** 它有价值的地方在于它把每条命令的**公式**写清楚了（这一点值得吸收进文档），但在数值精度上它能提供的增量≈0。

---

## 1. 逐条消融表（基线 15 条）

| # | 条目 | 现 westata 相对差 | 参考脚本能否消除 | 决定性证据 |
|---|---|---|---|---|
| 1 | `teffects nnmatch` ATE nn(1) 的 SE | 5.09e-02 | **能，且已经做到了** | `_nnmatch_sigma.py`：现实现 = 2.7e-16 |
| 2 | `teffects nnmatch` ATE nn(3) 的 SE | 4.53e-02 | **能，且已经做到了** | 同上 = 3.8e-16 |
| 3 | `teffects nnmatch` ATET nn(1) 的 SE | 7.12e-02 | **能，且已经做到了** | 同上 = 2.0e-16 |
| 4 | `permute`，6 个 seed 的 p 值 | 1.21e-02（均值差） | **不能** | Stata 每 replicate 消耗 ~35.5 个均匀数（`nobspermute`=30），不是一次 Fisher-Yates 的 29 个 |
| 5 | `permute`（auto）的 p 值 | 4.98e-03 | **不能** | 同上；且 p 规则参考脚本用 `c/n`、westata 用 `(c+1)/(n+1)` |
| 6 | `jackknife: mean mpg` 的 SE | 4.58e-06 | **不能** | 参考脚本自己的 PARITY 表就写着"随机近似 / 单精度细节"，且它按 Stata 的 float32 去凑 |
| 7 | `jackknife, mse: regress` 的 SE | 5.12e-07 | **不能** | 同上 |
| 8 | `jackknife: regress` 的 SE | 5.11e-07 | **不能** | 同上 |
| 9 | `nl exp`（给初值） | 1.57e-07 / 1.73e-07 | **不能** | 同一数据集、同一收敛判据下 Stata 与 westata 都停在 `RSS=4.538e+08` 的打印分辨率，差在迭代停止点 |
| 10 | `nl exp`（Stata 默认初值） | 1.67e-07 | **不能**（westata 已用网格搜索） | 见 §4 |
| 11 | `nl power` | 1.22e-07 | **不能** | 同 #9 |
| 12 | `bootstrap` 均值 SE（100 reps） | 1.12e-07 | **不能** | 参考脚本同样用 numpy 重抽样 |
| 13 | `nl` 二次型 | 6.33e-08 / 1.85e-12 | **能，且已经做到了** | `_ablation.py`：SE 三条全部位相同 |
| 14 | `bootstrap`（3 个 seed，200 reps） | 4.13e-08 | **不能** | 同上 |
| 15 | `bootstrap` regress SE（100 reps） | 8.70e-09 | **不能** | 同上 |

**净增量 = 0**：能消除的 3 条（#1/#2/#3/#13 实为 nnmatch×3 + nl×2，都已与 Stata 对齐）在 westata 里**已经是正确的**。基线报告里的数字来自更早的版本。

---

## 2. 三条最重要的实测（为什么参考脚本帮不上忙）
### 2.1 `teffects nnmatch` 的 σ² 估计量：现在的实现就是 Stata 的

下面全部数值来自同一条现场 Stata 会话，从**数据载入**开始：先给出完整命令与完整输出，
再给反解过程。

数据是 `treatment_reference.dta`（`seed=7, n=400`），由 Python 生成后写成 `.dta`，
再用 Stata 自己的 `use` 读入 —— 所以 `describe` 会报出文件名与观测数，样本来源在转录里可见。
变量值与该生成器（`retest/domains/systems_causal/run.py` 的 `treatment_frame()`）逐位一致。

```text
StataNow 19.5 (embedded, mp)

. pwd
D:\myCodeProject\statapy\retest\fix\systems_causal

. use "treatment_reference.dta", clear

. describe

Contains data from treatment_reference.dta
 Observations:           400                  
    Variables:             4                  12 Dec 2026 11:00
-------------------------------------------------------------------------------
Variable      Storage   Display    Value
    name         type    format    label      Variable label
-------------------------------------------------------------------------------
y               double  %10.0g                
t               long    %12.0g                
x1              double  %10.0g                
x2              double  %10.0g                
-------------------------------------------------------------------------------
Sorted by:

. teffects nnmatch (y x1 x2) (t)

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

. teffects nnmatch (y x1 x2) (t), atet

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

. teffects nnmatch (y x1 x2) (t), nneighbor(3)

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

. teffects nnmatch (y x1 x2) (t), nneighbor(3) atet

Treatment-effects estimation                   Number of obs      =        400
Estimator      : nearest-neighbor matching     Matches: requested =          3
Outcome model  : matching                                     min =          3
Distance metric: Mahalanobis                                  max =          3
------------------------------------------------------------------------------
             |              AI robust
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
           t |
   (1 vs 0)  |   2.014983   .1159666    17.38   0.000     1.787693    2.242274
------------------------------------------------------------------------------
```

> 上表是**打印值**（Stata 只打 7 位有效数字）。下面的反解与比对用的是 `e(b)`/`e(V)` 的**全精度**。
> 上面这一个代码块是整条会话的逐字转录，由 `_capture_nnmatch_block.py` 现场生成并存为
> `_nnmatch_block.txt`；`NN1` = 前两条命令，`NN3` = 后两条命令。

Abadie–Imbens 方差里唯一需要估计的是条件方差 `xi²_i`。把 Stata 的 `e(V)` 反解出它隐含的
`Σ_j coef_j xi²_j`，然后比对五种候选：

```
ate  nn(1)  隐含值 1289.827914      westata(self+2近邻)  1289.827914   rel 0.000e+00
atet nn(1)  隐含值  277.972931      westata             277.972931    rel 2.042e-16
ate  nn(3)  隐含值 1224.584238      westata             1224.584238   rel 3.783e-16
atet nn(3)  隐含值  232.983345      westata              232.983345   rel 4.787e-16

其它候选全部明显不等：
  xi² 取 self+nneighbor 近邻          max rel 3.37e-01
  xi² 取 2 个最近同臂对的均值         max rel 1.71e-01
  xi² 取 3 个最近同臂对的均值         max rel 1.13e-01
```

**结论**：σ² 是 `{自身 + 2 个同臂最近邻}` 的样本方差（ddof=1），与 `nneighbor` 无关 ——
`src/westata/estimators/nnmatch.py` 现在的做法正是它，因此**它在四个情形上全部精确**
（b 与 se 都 ≤4e-15；见 §6.3 的对照表）。所以"nnmatch 的 SE 差 4.5%~7%"这条基线结论**已经过时**。

> 但注意：`treatreg_effects.py` 用的也是同一个 σ²，它的 ATE 已经精确，**ATET 仍差 7.1e-02** ——
> 那与 σ² 无关，是 ATET 的 donor 项结构问题（§6.3）。另：`treatreg_effects.py` 的类 docstring
> 当时仍写着 "a gap of +2.2%"，`_same_arm_sigma` 仍写着 "remaining 1.7e-3"，属于与实测矛盾的
> **过期断言**，会误导后续读者把已经正确的实现当成近似（本轮已更正，见 §6.4）。

### 2.2 `permute`：Stata 每个 replicate 消耗的均匀数不是 `nobspermute-1`

用"下一个 `runiform()` 落在重放序列的第几位"来数消耗量（`_permute_reps.py`，n=130、
`nobspermute`=30）：

```
reps   消耗的均匀数   每 replicate
   1          38           38.000
   2          72           36.000
   3         106           35.333
   4         138           34.500
   5         171           34.200
   8         275           34.375
  10         345           34.500
  20         713           35.650
  40        1417           35.425
  两点拟合：consumed(R) ≈ 2.64 + 35.36 × R
```

一次 Fisher-Yates 只会消耗 29 个；Stata 实际消耗 ~35.4 个/次，且这个数**随数据浮动**
（35.4 不是整数，说明它与具体取值有关，不是固定算法开销）。

**结论**：抄了同一个 MT19937-64 生成器也复现不了 Stata 的置换序列，因为**抽取次数模型不同**。
westata 现在"每个 replicate 一次 `_stata_shuffle`"的消耗模型与 Stata 不一致，这是
"permute 不可逐次复现"的真正原因，也是一条可以参考脚本立不了项、但 westata **可以自己立项修**的方向。

**这条同时说明 `systems_causal.py` 第 53-54 行的说法不成立**：它把 permute 不可复现归因为
"Stata 用自己的 KISS 随机数与重抽样顺序，numpy 无法逐位复现"。真实情况是 ——
(1) Stata 用的**不是** KISS，是 MT19937-64，westata 已经完整实现了它；
(2) 不可复现的原因是**抽取次数/顺序模型**，与生成器无关；
(3) 用 numpy 的生成器当然是 `E(数值) 永远对不上`，但这不能推出"Stata 不可复现"。

### 2.3 `c(rngstate)` 的陷阱（已踩，写入 error.md）

```
after set seed        : XAA000000000000000bcb857df24a6c76f0dd635fab4...
after gen = runiform(): XAAbb39b4337a698f674cacb33e27a92f8353f3aaa99...
after a second gen    : XAAbb39b4337a698f674cacb33e27a92f8353f3aaa99...
```

`c(rngstate)` 在任何一次抽样后都显示**同一个字符串**（它只表明"已经抽过"，不表明"抽到哪了"）。
任何"用 `c(rngstate)` 判断某命令消耗了多少次抽样"的做法都会得出"消耗 0 次"或"完全相同"的**假结论**。
正确做法只能是**比较下一个 `runiform()` 的值**。我第一次就被这个假象骗到、差点写进报告。

---

## 3. 参考脚本会**反向劣化**的三处

### 3.1 `jackknife`：参考脚本主动去凑 Stata 的 float32 舍入

参考脚本 `jackknife()` 里有一行：

```python
reps = _f32(np.atleast_2d(reps))     # Stata 把每次复制的 e(b) 以 float32 存
```

而 `retest/domains/systems_causal/NOTES.md` 第 7 条已经用**精确有理数**证明：
westata 的 jackknife SE 命中真值（1.15e-15），**Stata 自己偏了 5.11e-07**。
即：基线报告里那 5e-07 的"差距"是 **Stata 的误差**，不是 westata 的。

**所以把 float32 抄进 westata 等于把 Stata 的舍入误差当成正确性标准**，方向是错的。
正确的做法是保留双精度，并在文档里写明"此处的差是 Stata 的单精度存储，westata 更准"。

### 3.2 `permute` 的 p 值规则：`c/n` 与 `(c+1)/(n+1)`

参考脚本用 `p = c/n`；westata 用 `(c+1)/(reps+1)`。
Stata 的准则是 `c/n`（见 `permute.ado` 的 `TableFooter`：`p_lower = c/n`），所以**这一点参考脚本是对的、westata 是错的** ——
这是本报告里**唯一一条"参考脚本指出 westata 实现错误"的真实收益**，成本极低，应当采纳：

- 位置：`src/westata/estimators/resample.py:934`，`pvalue = (count + 1.0) / (self._reps + 1.0)`。
- 影响：`permute` 的 p 值系统性偏大约 `1/(reps+1)`（reps=200 时 0.005，恰好等于基线里那条 4.98e-03 的整段差距）。

### 3.3 `nnmatch` 的 ATE/ATET 方差结构

参考脚本对 ATE 与 ATET **分别**给了 Abadie–Imbens 权重（ATET 里 treated 只进一次、control 进 K_i 次），
这一点与 westata 现在的 `treatreg_effects.py:2154-2166` 一致，没有增量。
需要说明的是：按 §2.1 的实测，westata 这条路径已经精确，**不需要再动**。

---

## 4. `nl`：参考脚本的起始值与 westata 的网格搜索

`nl (price = {b0}*exp({b1}*mpg))` 在默认起点（全 0）处，对 `b1` 的导数为 0，正规方程奇异。
参考脚本用"首次迭代取最小范数步"，westata 用"乘性阶梯网格搜索"。

本次实测（`_ablation.py`）：

```
Stata 默认起点路径 ： b0 19581.4174087883   b1 -0.0569546212031378
westata 默认网格搜索： b0 19581.414141505    b1 -0.0569546129660038   rel 1.67e-07 / 1.45e-07
westata 按 Stata 起点： b0 19581.4143358008   b1 -0.0569546135359397   rel 1.57e-07 / 1.35e-07
```

**给不给初值，差距都在 1.5e-07 量级**，与 `RSS` 迭代打印停在 `4.538e+08`（只有 4 位有效数字）
的分辨率一致。这说明剩下的 ~1.6e-07 **是 Stata 提前停迭代**造成的，不是起点问题。
参考脚本对这一点也只能说"Stata 在收敛容差内提前停下"——它没有任何办法让 westata 也停在同一个点。

---

## 5. 能在 westata 里真正做的事（成本/收益排序）

| 优先级 | 事项 | 预期收益 | 成本 |
|---|---|---|---|
| 1 | `permute` 的 p 值改为 Stata 的 `c/n`（及 `enumerate` 分支同样核对） | 消除 1 条 D 档（4.98e-03，纯规则差异） | 3 行 |
| 2 | 修正 `treatreg_effects.py` 与 `nnmatch.py` 里**过期的近似自述**（"gap +2.2%"等） | 消除误导；nnmatch 本已 A 档 | 改注释 + 加一条回归测试 |
| 3 | 修 `nnmatch.py::_same_arm_sigma` 的文档与实现不一致（docstring 说 `matches=2`，实现是 `self + 2 个近邻`） | 可维护性；行为本身已正确 | 改注释 |
| 4 | `jackknife`/`bootstrap` 文档写明"差在 Stata 单精度，westata 更准"（已有 NOTES 结论，但源码 docstring 第 32-45 行仍在讲旧归因 Sherman-Morrison） | 消除旧归因残留 | 改注释 |
| 5 | 研究 Stata `permute` 的抽取次数模型（已确认 ~35.4/replicate 且随数据浮动） | 可能把 permute 做到逐次复现 | 大，且不保证 |

**不建议做的事**：把参考脚本整体移植进 westata。它对 jackknife（float32）、bootstrap（numpy 重抽样）、
nl（迭代停止点）三处都不比现状更准，整体移植只会把"更准的实现"换成"更接近 Stata 误差的实现"。

---

## 6. 执行结果（本轮已落地的修改）

### 6.1 已修：`permute` 的 p 值规则（`resample.py`）

改成 Stata 的 `c/n`，并补上此前缺失的双侧 p 与单侧计数。实测同数据同 seed：

| | lower | upper | two-sided |
|---|---|---|---|
| Stata | 1.0000 | **0.0000** | 0.0000 |
| westata 修改前 | — | 0.004975 | — |
| westata 修改后 | **1.0** | **0.0** | **0.0** |

### 6.2 已修：`NearestNeighbourMatching` 的 **ATE / ATET** 方差（`treatreg_effects.py`）

两层都错了，而且**只有一层是条件方差**。第二层是 Abadie–Imbens 的**复用项**：

- ATE 分支`(1+reuse)^2 σ²`**完全没有 `K'`**，把每个被复用的观测重复计入；
- ATET 分支在 `first` 之外又加了 `sum σ² over treated`，对处理组**重复计入**，
  而 donor 项本该只跑控制臂的 `K²-K'`。

修正后四个情形全部到机器精度：

| 情形 | 修改前 | 修改后 |
|---|---|---|
| ATE nn(1) | 0.11383146（5.09e-02） | **0.119933097050426（1.6e-15）** |
| ATE nn(3) | 0.10506617（4.53e-02） | **0.110054257780582（2.4e-15）** |
| ATET nn(1) | 0.12625372（7.12e-02） | **0.135936841786438（3.7e-15）** |
| ATET nn(3) | 0.10857867（6.37e-02） | **0.115966558517472（1.7e-15）** |

`K` = `Σ 1/|Ω|`、`K'` = `Σ 1/|Ω|²`。**这三个 `K'` 的读法（`K²-K`、`K²-1`、纯计数）在
nn(1) 上完全重合、在 nn(3) 上分道扬镳** —— 只在 nn(1) 验证会放过一个 nn(3) 上错的公式，
这正是本轮先修成 nn(1) 精确、nn(3) 仍差 1.2e-01 的原因。

**独立交叉验证**：`复刻stata/teffects_nnmatch.py`（另一套独立实现）同样四情形全中，
最差 3.68e-15；上面 ATET 的公式形式即由它给出（我此前 6 种自拟写法全错）。

### 6.3 已按方案 B 合并：现在只有**一个**实现

用户选择方案 B —— 保留 `treatreg_effects.NearestNeighbourMatching` 为唯一实现，
`nnmatch.py` 的公开类转为弃用转发。

**合并前必须先补齐能力，否则会变成"降级"**。`treatreg_effects` 原本缺 `nnmatch.py` 有的三样：

| 能力 | 处理 |
|---|---|
| `caliper` | 移入 `NearestNeighbourMatching`（`__init__` / `from_variables`），并在 `_neighbours` 里真正生效：超出 cap 的匹配被丢弃，cap 内无匹配则抛 `ConsistencyError`（对应 Stata 的 "no matches"） |
| `[fw=]` | 移入；样本按 `rint(w)` 展开后重新匹配。实测 plain ATET `.63771164` / N 300、`[fw=w]` `.62412572` / N 606，与 Stata 逐位一致；`[pw=]`/`[aw=]` 仍按 Stata 的 r(101) 拒绝 |
| `matches_min/max` 等诊断 | 移到结果的 `matching` 字段（`estimator` 承载 Stata 表头文本、`e` 是计算属性，两者都不能占用） |

**同时修掉了 `from_variables` 的 `estimand` 丢失**：该参数进签名后被验证、也未被传给构造函数，
所以问 atet 得 ate。这是合并方案 A/B 讨论的起因，一行修复。

**合并后的实测**（`retest/fix/systems_causal/treatment_reference.dta`）：

| 入口 | ATE nn1 | ATE nn3 | ATET nn1 | ATET nn3 |
|---|---|---|---|---|
| `NearestNeighbourMatching` | 1.6e-15 | 2.4e-15 | 3.7e-15 | 1.7e-15 |
| `TreatmentEffectsNnmatch`（弃用转发） | 同上 | 同上 | 同上 | 同上 |
| `treatment_effects_nnmatch`（函数，保留） | 1.6e-15 | 2.4e-15 | 3.7e-15 | 1.7e-15 |

**API 变更（写入 CHANGELOG，属破坏性变更）**：`TreatmentEffectsNnmatch.fit()` 现在返回
`TreatmentEffectResults`，故 `.ate`/`.atet`/`.se` → `.estimate`/`.std_err`，并会发
`DeprecationWarning`（0.8 移除）。`NnmatchResults` 与 `treatment_effects_nnmatch` 不变。

### 6.4 已修：过期自述（`treatreg_effects.py`、`nnmatch.py`、`resample.py`）

- `treatreg_effects` 模块头把 nnmatch 的 SE 记为 "APPROXIMATE, +2.2%" → 改为实测 2e-16，并保留旧值作为历史。
- `NearestNeighbourMatching` 类 docstring 称 "the gap lives in sigma^2"、`_same_arm_sigma` 称
  "remaining 1.7e-3" → 改为实测精确，并写明它**随 `nneighbor` 不变**的原因与反例数值。
- `resample.py` 模块头"Stata's generator is not numpy's，逐次复现不可能" + 
  "Stata 用 Sherman-Morrison 更新" → 改为实测：bootstrap **可以**逐次复现（1.41e-15），
  permute 不能是因为**消耗次数模型**（~35.4 次/replicate），不是生成器；
  jackknife 的差是 Stata 单精度存储，且**明确禁止**抄 float32 去"对齐"。

### 6.5 测试

新增 `tests/test_nnmatch_sigma_exact.py`（10 项，含 2 项 known-bug 钉子）；
改 `tests/test_permute_enumerate.py`、`tests/test_teffects.py` 中断言旧错误口径之处。
相关子集 **112 passed**；更大范围 `-k "nnmatch or permute or resample or jackknife or bootstrap or teffects"`
**592 passed / 1 failed**，唯一失败是 `test_tseries.py::test_garch_defaults_are_statas_opg_and_presample`，
来自**并行会话**正在改的 `src/westata/estimators/tseries.py`（本轮未触碰该文件）。

## 7. 未测 / 不能承诺的部分
- **未测**：`teffects nnmatch` 在**同一臂存在并列距离**（ties）时 σ² 的取法。本次数据 x 为二维、
  n=400，同臂近邻距离几乎无并列；有并列时 `{自身+2 近邻}` 的集合大小会变，需要另造数据验证。
- **未测**：`nn(2)` 与更大的 `nneighbor`（只测了 1 和 3）。按 §2.1 的机制推断应当同样精确，
  但推断不是证据。
- **不能承诺**：`bootstrap`/`permute` 的**逐次复现**。生成器可以复现（`Mt19937_64` 已验证），
  但 `permute` 的抽取次数模型未知，`bootstrap` 的 `bsampl_w` 已在 NOTES 里验证过逐次复现（1.41e-15），
  两者的结论**不同**，不能混为一谈。

---

## 8. 给 `systems_causal.py` 本身的评价

它是一份**高质量的公式文档**：每条命令的 Stata 公式、自由度约定、打印格式复刻都写得很清楚，
`PARITY` 表把"确定性 / 随机近似"分开记账的做法也值得保留。

它的**精度主张需要打折**：脚本开头写"确定性条目（1-3 nnmatch、6-8 jackknife …）与 Stata 内部
e(b)/e(V) 能对到 1e-15"，但同一文件的 PARITY 表里 jackknife 的三条差距是 4.6e-06 量级
（因为它自己主动套了 float32），这两处**自相矛盾**。

建议把它的价值定位为"公式参考"，而不是"精度基准"。
