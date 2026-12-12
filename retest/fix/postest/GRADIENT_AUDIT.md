# 数值导数精度审计（westata）

审计对象：`D:\myCodeProject\statapy\src\westata\`
审计方式：只读。除本文件外未修改任何文件（一次误建的临时探针 `retest/fix/postest/_probe_tmp.py` 已在同一条命令里执行并删除，`Test-Path` 返回 `False`）。
行号基准：**2026-12-12 13:0x 的磁盘状态**，以各文件当时的行数为锚（tobit 1397 / limited 5873 / weighted 756 / discrete 4868 / counts 1895 / panel 4048 / panel_nonlinear 4989 / estimators/nonlinear 3300 / tseries 8367 / varbasic 1436 / irf_graph 1165 / teffects_ra 460 / quantile 1440 / margins 2273 / least_squares 232 / postestimation/nonlinear 1063）。

> ⚠️ 并发修改提醒：审计期间 `postestimation/nonlinear.py`（12:46:38）、`least_squares.py`（12:46:00）、`margins.py`（12:48:34）、`panel_nonlinear.py`（12:48:55）正被其它 agent 改写。`postestimation/nonlinear.py` 在审计开始时扫描到的还是 `h_j = 1e-6*max(1,|b_j|)` 的数值梯度（原 861 行），12:46 之后已被**符号前向微分 `_Dual`** 替换（现 1063 行）。本报告第 1、3 节按新版本判定，第 2 节列出它当前**仍然保留**的数值兜底及其命中行。若这些文件再次变动，第 2 节的行号需重核。

---

## 1. 判定标准（本次缺陷类的定义与参考实现）

### 1.1 缺陷类的形式定义

设对目标量 φ 的第 j 个分量做差分，步长 h_j。中央差分的两项误差：

- 截断误差 ≈ `h_j² · φ'''/6`（一阶导数）、`h_j² · φ''''/12`（二阶导数）；
- 舍入误差 ≈ `ε·|φ| / h_j`（一阶导数）、`ε·|φ| / h_j²`（二阶导数）。

**本缺陷类 = 步长里的加性绝对下限。** 形如

    h_j = C · max(1, |x_j|)            # ← 缺陷形态
    h_j = C · max(|x_j|, 1e-6)         # ← 同一缺陷类（只是下限换了数值）
    h_j = 常数                          # ← 极端形态：对全部坐标都绝对

当被扰动量的量级远小于 1（回归系数 0.0066、系数 3e-5、`_cons` 以外的截距类参数）时，`h_j` 退化为常数 C，此时**相对扰动 h_j/|x_j| 与 |x_j| 成反比**：同一个步长规则对 `41.0` 是 1e-6 的相对扰动，对 `0.0066` 就是 1.5e-3 的相对扰动（150 倍），截断误差随之放大 150 倍。而若步长是纯相对，相对扰动对所有量级都是常数。

正确形态（本仓库的参考标准）：

    h_j = C · ε^(1/k) · max(1, |x_j|)        # C 由实测标定
    或  h_j = C · ε^(1/k) · |x_j|            # 纯相对，无 1 的下限
    再叠加一级 Richardson 外推（把 h² 项消掉）

### 1.2 参考实现（`postestimation/margins.py`）

`margins.py:583-607` 的常量块，`margins.py:606` / `:607` 的取值：

```python
_COVARIATE_STEP = 3.0 * float(np.finfo(float).eps ** 0.25)   # margins.py:606
_PARAMETER_STEP = float(np.finfo(float).eps ** (1.0 / 3.0))  # margins.py:607
```

- `margins.py:610-611` `_covariate_steps(values) = _COVARIATE_STEP * np.maximum(1.0, |values|)`
- `margins.py:614-615` `_parameter_steps(values) = _PARAMETER_STEP * np.maximum(1.0, |values|)`
- `margins.py:618-621` `_richardson(first, first_half) = (4*first_half - first)/3`
- `margins.py:925-997` `_numeric_statistic_and_gradient`：对**参数**用 `h` 与 `h/2` 中央差分各一次再 Richardson（`:996`）；对**协变量**同样两级（`:960-969`）。

参考实现**仍然带 `np.maximum(1.0, ...)` 下限**（`margins.py:611`、`:615`），所以对 `0.0066` 这种系数，它的参数步长是 `6.06e-6 × 1 = 6.06e-6`，仍是 9e-4 的相对扰动。它靠的是 **Richardson 外推** 把 h² 项消掉，而不是靠去掉下限。这一点很重要：**"照抄 margins 的步长规则"不等于修好**，`max(1,|x|)` 必须在"被扰动量可能远小于 1"时配合 Richardson，或改成纯相对。

`margins.py:546-557` 的 docstring 与实现一致（`:549-550` 明确写 `h = eps^(1/4)*max(1,|value|)` 加一次 Richardson），且 `:556-557` 给了实测扫描（`logit` 后 `dydx(weight)`：h=1e-3→4.9e-6，1e-6→7.1e-3，1e-8→7.0e-1）。**该处精度声明与步长规则自洽。**

另有一处**不带** `h` 覆写、直接复用同一组步长与 Richardson：`margins.py:2177-2197`（因子变量、无解析族的 `margins, dydx()` 路径，`:2183` 用 `_parameter_steps`，`:2197` 用 `_richardson`）。**该处也已经是正确形态。**

### 1.3 参照实测量（本次审计新做，全部在内存中完成，未落盘）

**(a) 一阶导数，复刻 nlcom 的表达式 `_b[0]/_b[1]`，`b = [41.0, 0.0066]`**（auto.dta 中 mpg 回归的 `_b[weight]=-0.0058`/`_b[foreign]` 的量级），与解析梯度对比：

| 步长规则 | Richardson | 梯度相对误差 | SE 相对误差 |
|---|---|---|---|
| `1e-6·max(1,\|x\|)`（nlcom 原规则） | 否 | **2.30e-08** | 2.30e-08 |
| `1e-6·max(1,\|x\|)` | 是（1 级） | 2.02e-10 | **4.22e-14** |
| `ε^(1/3)·max(1,\|x\|)`（margins 参数步长） | 否 | 8.42e-07 | 8.42e-07 |
| `ε^(1/3)·max(1,\|x\|)` | 是 | 5.68e-12 | 1.34e-13 |
| `ε^(1/5)·max(1,\|x\|)` | 否 | **1.27e-02** | 1.27e-02 |
| `ε^(1/5)·max(1,\|x\|)`（一阶导数的理论最优步长） | 是 | **4.02e-05** | 4.02e-05 |
| `ε^(1/3)·\|x\|`（纯相对，无下限） | 否 | 3.46e-11 | 3.46e-11 |

结论三条，直接支撑后面的排名：
1. `1e-6·max(1,|x|)` 在这里确实只有约 7-8 位有效数字（2.30e-08），**不是** Stata 输出的 7 位所要求的精度（需 ≤5e-10）。任务前提中"2e-6 的 SE 偏差"与本次不同数据点上的 2.3e-08 不矛盾——两者都是"截断误差随 h·(相对扰动) 放大"的同一机制，绝对大小取决于表达式。
2. 同样的步长加一级 Richardson 就降到 4.22e-14；**margins 的 `ε^(1/3)` 步长单独用反而更差（8.4e-7）**，它靠的完全是 Richardson。`ε^(1/5)` 是**一阶导数无 Richardson** 的最优步长（`ε^(1/5)=7.4e-4`），配上 Richardson 反而退化到 4e-5——因为 `ε^(1/5)` 已经是截断/舍入的平衡点，再外推等于在舍入噪声上放大。**这条对"最小修复"很关键：照着 margins 抄 `ε^(1/3)` 而不抄 Richardson 会变差。**

**(b) 二阶导数（Hessian → SE），`|ℓ|` 为对数似然量级**，只考虑舍入地板 `ε|ℓ|/h²`：

| h | `|ℓ|=100` 相对舍入地板 | `|ℓ|=1000` 相对舍入地板 |
|---|---|---|
| 1e-6 | 2.2e-04 | 2.2e-04 |
| 1e-5 | 2.2e-06 | 2.2e-06 |
| 1.5e-5 | 9.9e-07 | 9.9e-07 |
| 1e-4 | 2.2e-08 | 2.2e-08 |
| 4e-4 | 1.4e-09 | 1.4e-09 |

**(c) 在良定模型上的十进实测**（logit，n=600，2 参数，把数值 Hessian 反演成 SE 后与解析 Hessian 对比）：

| h | 直接二阶差分 | +1 级 Richardson |
|---|---|---|
| 1e-6 | **7.57e-05** | 1.12e-04 |
| 1e-5 | 6.18e-07 | 3.65e-06 |
| 3e-5 | 1.04e-07 | 1.10e-07 |
| 1e-4 | 4.34e-09 | 3.32e-08 |
| 4e-4 | 1.90e-08 | **7.30e-10** |

（Poisson，n=200，3 参数，同一方法：h=1e-6 直接 2.8e-5、1e-5 直接 9.2e-8、1e-4 直接 7.5e-9、4e-4 直接 8.8e-8 而 Richardson 3.3e-10。）
**结论：对 Hessian，"小步长 + Richardson"与"大步长"都能达到 1e-9 量级；但"小步长且无 Richardson"（1e-6、1e-5）根本达不到。这与 `discrete.py:782-786`、`weighted.py:400-406`、`least_squares.py:118-122` 三处注释里的实测（`1e-6` 是舍入坑、`1e-4`~`4e-4` 才是最优）**完全一致**，说明这三处注释可信，而**没有**做这种标定的定点用 `1e-5`/`1e-6` 的位置不可信。

**(d) `approx_hess`（statsmodels 0.15.0）的确切语义**（`statsmodels.tools.numdiff: _get_epsilon` / `approx_hess3` 源码）：
`approx_hess` 是 `approx_hess3` 的别名；传入标量 `epsilon=h` 时步长是**绝对常数 h**（`h.fill(epsilon)`），且 `h` 作为 `ax.scale` 被 `@Substitution` **排除在函数签名之外**，所以 `approx_hess` 的 `h` 绝不可能"随 |x| 缩放"。它默认的 `ε^(1/4)·max(|x|, 0.1)` 在显式传 `epsilon` 时完全失效。这一点决定了第 4 节 H-05 的性质。

**(e) 一条否证（避免夸大风险）**：整数型参数的步长在 `max(1,|x|)` 下是显式的（`h=1e-5`），并不"丢精度"，只是不够精确；`n` 型参数若量级为 1000，`max(1,|x|)` 会给出 1e-2 的步长，这**有截断误差但不会被舍入吃掉**。所以 `max(1,|x|)` 真正出错的是**小**参数，不是大参数。审计中凡标注"小参数风险"的，都是指 `|x| ≪ 1`。

---

## 2. 命中的位置清单

图例：格式 **O**=单侧差分，**C**=中央差分，**C2**=二阶中央差分；**R1**=一次 Richardson；**N/A**=无差异（解析）。"受影响量"一列区分 **(a) 上报统计量** / **(b) 仅收敛或诊断** / **(c) 无害**。

### 2.1 后估计（postestimation）——直接进入上报的 SE / 置信区间

| # | file:line（步长 / 差分式） | 步长规则 | 格式 | Richardson | 被扰动量可 ≪1？ | 预计精度 | 风险 |
|---|---|---|---|---|---|---|---|
| P-01 | `postestimation/nonlinear.py:103` 常量 / 解析路径 `:860`、`:749` | 已改为**符号前向微分** `_Dual`（`:348-433`）；`_GRADIENT_STEP=1e-6` 仅作残留常量 | 解析 | N/A | N/A | 机器精度（rational/polynomial 表达式） | **(c) 无害**（`_gradient` 已不调用它） |
| P-02 | `postestimation/nonlinear.py:503-537` `_numeric_gradient`；步长 `:520`，差分式 `:526` | `1e-6 · max(1,\|b_j\|)` | C | 无 | **是**（任何 \|b\|≪1 的系数） | 实测 2.3e-08 相对（≈7-8 位，见 1.3a） | **(a) 已不可达**——`:498-500` 只在 `function` 不是 `_Expression` 时才进；`nlcom`（`:860`）与 `_Constraint.gradient`（`:749`）都直接走解析式。**仅为死代码，但保留了缺陷形态的副本**（见 4.1） |
| P-03 | `postestimation/margins.py:606-607`，`:610-615`；差分式 `:960-969`（协变量）、`:996`（参数） | `3·ε^(1/4)·max(1,\|v\|)` / `ε^(1/3)·max(1,\|v\|)` + R1 | C | **R1** | 参数可以（但 R1 已消除 h² 项） | 注释声明 2.5e-5（`:596-605` 表）；1.3(a) 实测同规则 1.3e-13 | **(c) 已正确**——参考实现 |
| P-04 | `postestimation/margins.py:2183` 步长 / `:2190`、`:2196` 差分式 | 同上 `_parameter_steps` + `_richardson`（`:2197`） | C | **R1** | 是 | 同上 | **(c) 已正确** |
| P-05 | `postestimation/irf_graph.py:579` / `:583-586`（`gradient_beta`） | `1e-7 · max(\|β_j\|, 1e-4)` | C | 无 | β 一般 O(0.1-1)，`1e-4` 下限只在小系数时生效 | 系数相对扰动 ≥1e-4 时截断误差 ~1e-8·f'''；未测定（VAR 系数尤其滞后 2+） | **(a) 中**——IRF 的 SE（`stderr[step,response,impulse]`，`:606`）；VAR 滞后系数常见 0.01~0.05，绝对步长仍为 1e-4 → 相对扰动 2e-3~1e-2，截断误差显著；修复需加 R1 |
| P-06 | `postestimation/irf_graph.py:591` / `:599-602`（`gradient_sigma`） | `1e-9 · max(\|σ_ij\|, 1e-16)` | C | 无 | σ 元素 O(1e-2~1) | 相对扰动 1e-9 量级 → 舍入主导，底 char 的截断误差极小，但 `cholesky` 在 1e-16 下限时可能直接失败 | **(a) 低-中**——σ 扰动进入 `np.linalg.cholesky`（`:561`），步长过小不是截断问题而是鲁棒性问题；未测定 |

### 2.2 估计器——进入上报 e(V) / SE 的 Hessian 与 score

| # | file:line（步长 / 差分式） | 步长规则 | 格式 | Richardson | 被扰动量可 ≪1？ | 预计精度 | 风险 |
|---|---|---|---|---|---|---|---|
| E-01 | `estimators/least_squares.py:88` `HESSIAN_STEP=1e-5`；`:197-199` `increments = step*max(|point|,1)`；差分式 `:206-208`（微分解析梯度）/ `:219-229`（微分目标） | `1e-5·max(1,\|x\|)` | C2 | 无（`calibrated_hessian:162` 的 R1 只在 `panel_nonlinear._covariance` 走，见 E-05） | 是 | 见 1.3(b)(c)：`|ℓ|`~100-1000、h=1e-5 时**舍入地板 2e-6**；实测 logit 6.2e-7、Poisson 9.2e-8 → **5-7 位** | **(a) 高**（凡不经 `calibrated_hessian` 的调用者：`discrete._ModelMixin.hessian`→`numerical_hessian(self.loglike,...)`；`nonlinear._numerical_hessian`；`panel_nonlinear._numerical_hessian`） |
| E-02 | `estimators/limited.py:484-485`（调用 `numerical_hessian` 默认步长）→ E-01 | 同 E-01 | C2 | 无 | 是（`/sigma`、截距） | 同 E-01 | **(a) 高**——但注意 `limited.py:431-436` 明确说"有解析 score 时应差异 score"，`:485` 在有 `_score` 时确实传了 `gradient=`，此时差分对象是**一阶**导数，误差变为 `ε/h=2e-11` 量级 → **(a) 中**；`_score is None` 的类（`truncreg` 之外的自实现类）才是 1e-5 的二阶差分 |
| E-03 | `estimators/discrete.py:2575`（`_nb1_information`）/ 差分式 `:2582-2585` | `1e-6·max(|θ|,1)` | C（对解析 score） | 无 | 是（β 可 ≪1） | 一阶差分 `ε/h≈2e-10` 舍入，无 h² 项 → 声明"accurate to about eps/h"（`:2571`）与规则自洽 | **(c) 已正确**（见 3.2） |
| E-04 | `estimators/discrete.py:2816` / `:2817-2819`（`_nb2_analytic_information` 的 `(phi,phi)` 元） | **绝对常数 1e-6**（仅此一元） | C | 无 | `lnalpha` 一般 O(-1~1)，可 ≪1 | 一阶差分对解析 score：`ε/h`；1e-6 对 `|lnalpha|="1e-3"` 是 1e-3 相对扰动，h² 项仍在 | **(a) 低-中**——注释 `:2774` 自报该元 `~1e-8`，与该规则自洽 |
| E-05 | `estimators/panel_nonlinear.py:191` 默认 `step=1e-5` → `least_squares.numerical_hessian`；但 `_covariance`（`:250-256`）**实际调用** `calibrated_hessian`（`:253`） | 自适应（候选 1e-2…1e-5，按误差估计取第一个局部最优 + R1，`least_squares.py:146-170`） | C2 | **R1** | 是 | `least_squares.py:107-116` 实测：`h=1e-2` 时 SE 与 Stata 差 3e-7，`1e-5` 时差 4e-5 | **(c) 已正确**（xtlogit/xtprobit/xttobit/xtpoisson-re 的模型型 VCE） |
| E-06 | `estimators/panel_nonlinear.py:1659` 默认 `step=1e-5`；`:1721` `increments = step*max(|θ|,1)`；差分式 `:1726-1730` | `1e-5·max(1,\|θ\|)` | C（对 per-panel 负对数似然） | 无 | 是（β 可 ≪1，`\lnσ²` O(-3) 则 ok） | 一阶差分：`ε·\|ℓ_panel\|/h`；`\|ℓ_panel\|`~5-20 → 1e-14~1e-13 绝对，可忽略；截断 h²=1e-10·f''' | **(a) 低**（`xtlogit/xtprobit vce(robust)` 的 meat；`:1734-1742` 实测与 Stata 到 6 位吻合） |
| E-07 | `estimators/panel_nonlinear.py:4244-4252`（`_objective_gradient`，步长 `:4250`）/ 二阶式 `:4538-4540` | `1e-5·max(abs,1.0)` | **C2 套 C**（外层差分 `_objective_gradient`，内层再差分目标） | 无 | 是（**`/ln_r`、`/ln_s` 起点是 `ln(100)=4.6`**，量级>1，故其步长为 4.6e-5；β 为 O(1)） | 双重差分：外层 `ε|∇ℓ|/h_out`，内层 `ε|ℓ|/h_in` → 1.3(b) 量级 1e-6~1e-4 **再乘一次放大**；`\|ℓ\|`~1e2-1e3 | **(a) 高**——`xtnbreg, re` 的 e(V) 全靠它（注释 `:4528-4530` 明说"no transcribed gradient, objective is smooth, so the step is chosen relative to each parameter"——**该声明与实测不符**：1e-5 是舍入坑，见 1.3(b)(c)） |
| E-08 | `estimators/panel_nonlinear.py:2832`、`:3152`、`:3405` 各调 `_covariance` → 走 E-05 | 自适应+R1 | C2 | **R1** | 是 | 同 E-05 | **(c) 已正确** |
| E-09 | `estimators/tobit.py:511`（清华 `_numerical_gradient`，`:519` 处）/ `:512`（`_numerical_hessian`） | `1e-6·max(\|θ\|,1)` / `1e-5·max(\|θ\|,1)` | C / C2 | 无 | 是 | 仅用作 Newton 方向 | **(b) 仅收敛**——`tobit.py:512` 的 Hessian 只用于 Newton 步，最后 VCE 用解析 Hessian `:1235-1299` |
| E-10 | `estimators/tobit.py:529` / `:533-535`（加权路径 per-observation score） | `1e-6·max(\|θ_p\|, 1e-6)` | C | 无 | 是 | 一阶 `ε/h`；`1e-6` 下限对 `\|θ\|<1e-6` 才生效 | **(a) 低**——加权稳健 VCE 的 meat；`:541` 注释称对 Stata e(V) 5e-5 |
| E-11 | `estimators/tobit.py:544` / `:551-556`（加权路径 bread） | `1e-5·max(\|θ\|,1)` | **C2 套 C**（`_row_loglike` 差分两次） | 无 | 是（截距、/lnσ） | 同 E-07 的双重差分；`:541` 声称 5e-5 vs 整目标的 5e-3 | **(a) 中**——加权 `tobit` 的 e(V) |
| E-12 | `estimators/limited.py:562-573` `_limited_gradient`（`1e-6·max(1,\|x\|)`）、`:576-592` `_limited_hessian`（`1e-5·max(1,\|x\|)`）；调用点 `:992-993`、`:3811-3812`、`:4886-4887` | 同 E-01 家族 | C / C2 | 无 | 是 | 仅 Newton 方向 | **(b) 仅收敛** |
| E-13 | `estimators/limited.py:1008` / `:1012`（`truncreg/intreg` 加权路径 per-obs score） | `1e-6·max(\|θ\|,1e-6)` | C | 无 | 是 | 一阶 | **(a) 中**——加权稳健 meat |
| E-14 | `estimators/limited.py:1018` / `:1019-…`（同上的 bread） | `1e-5·max(\|θ\|,1)` | C2 | 无 | 是 | 1.3(b)：2e-6 地板 | **(a) 中**——加权 `truncreg/intreg` 的 e(V) |
| E-15 | `estimators/limited.py:2755` / `:2762-2765`（`_etregress_ml_gradient`） | `1e-6·max(1,\|θ\|)` | C | 无 | 是 | 一阶 `ε/h`；仅用于 `:5135`、`:5141` 的**收敛判定**（以及 Hessian 若用它则危险——但 `:5205` 用的是**解析** `_etregress_ml_row_scores`） | **(b) 仅收敛** |
| E-16 | `estimators/limited.py:3828` / `:3831-3841`（`heckman` 加权路径 information） | `1e-5·max(\|θ\|,1)` | **C2 套 C**（差分 `_heckman_ml_row_loglike` 两次） | 无 | 是（`select:_cons` 常见 ≪1） | 双重差分 → 1e-6~1e-4 量级 | **(a) 高**——加权 `heckman, ml` 的 e(V) |
| E-17 | `estimators/limited.py:4031` / `:4038-4041`（`heckman, ml` 非加权 information） | `1e-6·max(1,\|θ\|)` | C（对**解析** `_heckman_ml_gradient`） | 无 | 是 | `ε/h`；`:4020-4022` 实测一步 1e-6 精确到 Stata 17 位、1e-4 时 5.0e-6 | **(c) 已正确**（对该模型；见 3.5） |
| E-18 | `estimators/limited.py:4090` / `:4097-4100`（约束路径 `heckman`） | `1e-6·max(1,\|θ\|)` | C（解析梯度） | 无 | 是 | 同上 | **(c) 已正确** |
| E-19 | `estimators/limited.py:4905` / `:4912-4915`（`etregress` pweight 路径） | `1e-5·max(\|θ\|,1)` | **C2 套 C** | 无 | 是 | 双重差分 | **(a) 高**——加权 `etregress, ml` 的 e(V)；`:5164-5178` 与 `:5200-5204` 已证明"差分两次"比"差分解析 score 一次"差 1e-3，这里是**同一个已判死的做法**在加权分支上仍然在用 |
| E-20 | `estimators/limited.py:5185` / `:5189-5192`（`etregress, poutcomes`）与 `:5196` / `:5205-5208` | `1e-5·max(\|θ\|,1)` | C（对解析 `_etregress_*_row_scores`） | 无 | 是 | 一阶 `ε/h`；`:5204` 声称 2.5e-8 | **(c) 已正确** |
| E-21 | `estimators/limited.py:3255` / `:3262`（`_probit_fit` 观测信息） | **绝对常数 1e-6** | C（对解析 score） | 无 | 否（probit 系数 O(0.1-1)，但无单位保证） | 一阶 `ε/h`；`:3246` 声明 "accurate to roughly eps/h" 与规则自洽；`:3241` 实测 1.77e-11 | **(c) 已正确** |
| E-22 | `estimators/weighted.py:371` / `:375-377`（`_per_observation_scores`） | `1e-6·max(\|θ\|,1e-6)` | C | 无 | 是 | 一阶 | **(a) 中**——加权 `mlogit/ologit/oprobit` 的 meat |
| E-23 | `estimators/weighted.py:407` / `:411-418`（`_weighted_information`） | `1e-4·max(\|θ\|,1)` | C2 | 无 | 是 | `:400-406` 实测：1e-4 时 SE 0.3556611 vs 3e-5 的 0.3556590，1e-5 掉到 0.3557358 | **(a) 中-高**——加权 `mlogit` 的 e(V)；注释**自洽**（实测就是 1e-4 好），但仍是 `max(1,\|x\|)` 且无 R1 |
| E-24 | `estimators/weighted.py:142`、`:152`、`:158` / `:163-169`（`_newton_polish`） | `1e-6·max(\|γ\|,1)` 一阶、`1e-5·max(\|γ\|,1)` 二阶（且二阶是**C2 套 C**） | C / C2 | 无 | 是 | 仅精化 | **(b) 仅收敛**——注意：`_newton_polish` 作用在 **缩放后** 的 `gamma = θ·scale`（`:209-224`），因子已被 `_column_scale` 归一，故此处 `max(1,·)` 失效程度较轻 |
| E-25 | `estimators/nonlinear.py:299` `_DIFFERENCE_STEP=1e-6`，`:1013` / `:1018-1020` | `1e-6·max(1,\|p\|)` | C | 无 | 是 | 仅收敛判定 | **(b) 仅收敛**——`:2114`、`:2963`、`:3013` |
| E-26 | `estimators/nonlinear.py:307` `_JACOBIAN_STEP=1e-5`，`:1044` / `:1049-1052` | `1e-5·max(1,\|p\|)` | C | 无 | 是 | `:305-306` 声称 1e-5 时 SE 到 Stata 1.4e-12、1e-6 时 7.1e-11 | **(a) 中**——`nl` 的 VCE 是 `(J'J)^-1`（`:2184`、`:176`）；注释的实测**可信**（它是那个量在每一步上的抖动，不是相对截断误差），但 `max(1,\|p\|)` 对 `\|p\|≪1` 的 `nl` 参数（如 `{b1}=3e-5`，见 `weighted.py:189` 的 auto 例）仍会把相对扰动放到 3e-2 |
| E-27 | `estimators/nonlinear.py:636-745`（`_gauss_newton_covariance` / 秩检验噪声地板，`:690`） | **不是差分**：噪声地板 `ε·max(pred_scale,1)/(_JACOBIAN_STEP·‖J_k‖)` | N/A | N/A | N/A | 该公式**自洽**（`:680-689` 推导与实测 8.8e-10 / 3.3e-5 一致） | **(c) 无害**——但它把 `_JACOBIAN_STEP` 当成常量写死，若将来改成纯相对步长，`:690` 必须同步改 |
| E-28 | `estimators/nonlinear.py:1296` / `:1300-1302`（`frontier_scores`） | `1e-6·max(\|θ\|, 1e-6)` | C | 无 | 是 | 一阶 | **(a) 中**——`frontier` 的 `vce(opg)` 与 `vce(robust/cluster)` 的 score（`:3119`、`:3137`）；`σ_v`、`σ_u` 可达 1e-3 量级 → 相对扰动 1e-3 |
| E-29 | `estimators/nonlinear.py:1470` / `:1476-1481`（`frontier_exponential_information`） | `1e-6·max(|θ|,1)` | C（对解析 `frontier_exponential_gradient`） | 无 | 是（`lnsig2u` 可 ≪1） | `ε/h` | **(c) 已正确**——但见 5.2：`frontier_exponential_information` 在当前代码里**没有调用点**（grep 仅命中定义 `:1456`） |
| E-30 | `estimators/nonlinear.py:2853` / `:2859-2861`（`frontier` 的 tnormal/het 路径） | **绝对常数 1e-5** | C | 无 | 是（β 与 `lnsig2v/u` 混合） | 一阶，`ε/h` | **(b) 仅收敛**——其后 `:3059` 用 `_numerical_hessian(negative, theta)` 得 SE，那里走 E-01 的 `1e-5·max(1,·)` + 二阶差分 → **(a) 中-高**；且 `:3025-3039` 自己的实测说 tnormal 的 Hessian 路线"objective Hessian gives 4.0e-4 SE error at step 1e-5" |
| E-31 | `estimators/nonlinear.py:3053`、`:3059`、`:3061-3063` → E-01 | 1e-5·max(1,·) 或 `gradient=` 一阶 | C2 / C | 无 | 是 | 注解 `:3034-3039`：目标 Hessian 在 1e-5 时 4.0e-4、1e-6 时 1.3e-1；走解析梯度时"4.6e-6 from 1e-4 to 1e-6" | **(a) 中-高**——`frontier` 的 e(V)；pweight 分支（`:3053`）与 tnormal 分支（`:3059`）都是目标二阶差分 |
| E-32 | `estimators/discrete.py:767-795`（`_richardson_hessian`）；步长 `:768` `step=4e-4`，`:791-794` | 绝对常数 4e-4，`ratio=2`，`(ratio²·fine − coarse)/(ratio²−1)` = **R1** | C2 | **R1** | 否（绝对步长，与参数量级无关） | `:775` 自报 zip 2e-4→1e-7、ztp 4e-7→2e-8；1.3(d) 的 approx_hess 实测 4e-4/1e-4 时为 1.8e-8/2.0e-9 | **(c) 已正确**（`counts.py:905` 唯一调用） |
| E-33 | `estimators/counts.py:905`（`_information` → E-32） | 同 E-32 | C2 | **R1** | 同 E-32 | 同 E-32 | **(c) 已正确**；`counts.py:63-65` 明说 robust/cluster VCE 尚未对 Stata 验证 |
| E-34 | `estimators/panel.py:2928` / `:2938-2943`（`_panel_weighted_re_ml_inference`） | **绝对常数 1.5e-5**（对 `(vu, ve, beta)`） | C2（四点格式） | 无 | beta 可 ≪1（价格系数 3e-5） | 1.3(b)：`|ℓ|`~1e3、h=1.5e-5 → **1e-6**；`:3000` 与 Stata 对齐的声明无法由该步长支持到 1e-9 | **(a) 高**——加权 `xtreg, mle` 的全部 e(V)（`:3394-3399` 直接把 `_vcov` 当 covariance） |
| E-35 | `estimators/panel.py:3112` / `:3114-3116`（`_mle_variance_component_se` 的 Newton 精化） | **绝对常数 1e-6**（对 `log σ`） | C（对 ll）+ C2 | 无 | `log σ` O(-1)，尚可 | 仅 Newton | **(b) 仅收敛**——`:3096-3102` 注释承认"七位小数在这里会动" |
| E-36 | `estimators/panel.py:3207` / `:3217-3222`（`_mle_variance_component_se` 的 information） | **绝对常数 1.5e-5**（对 `(vu, ve, beta)`） | C2（四点） | 无 | beta 可 ≪1 | 同 E-34 | **(a) 高**——`xtreg, mle` 的 `se(/sigma_u)`、`se(/sigma_e)`、`se(rho)`（`:3239-3253`），且 `:3257-3274` 的 CI 用 `exp(log s ∓ z·se/s)`，se 的 1e-6 相对误差会直接进到第 7 位 |
| E-37 | `estimators/quantile.py:729` 带宽 `h`；`h = min(h, 0.5·min(τ,1-τ))`（`:732`）；差分式 `:739-751` | 自适应（Hall-Sheather 带宽 **按 Stata 的 `qreg.ado:547-550` 推导**，含 fweight 用 `sum(w)` 的分支） | C（两个 LAD 解） | 无 | N/A（这是 Stata 自己的 bwidth，不是数值微分步长） | 与 Stata 共用同一 h，故一致 | **(c) 无害**——这是**算法参数**而非舍入步长；`h` 被 `:732` 截断到 `(0,1)` 内，与 Stata 一致 |
| E-38 | `estimators/teffects_ra.py:424` / `:429`（`_jacobian`） | **绝对常数 1e-7** | **O（单侧）** | 无 | 是（含 `tau`、`po0`、`beta`） | 一阶单侧：截断 O(h)=1e-7，舍入 `ε·\|ḡ\|/h`≈2e-9/1e-7=2e-9 → **约 7 位** | **(a) 中-高**——ATE 的 SE（`:434`）与 CI（`:459`）。单侧差分在本仓库别处已被明确判为缺陷（`limited.py:5200-5204`："one-sided carries O(h) truncation error… halving h halved the gap exactly… Centrally differencing removes it: 2.5e-08"）；这里是**同一个已判死的缺陷类**，且步长是绝对常数 |
| E-39 | `estimators/treatreg_effects.py:1362-1414`（`_jacobian`） | N/A | N/A | N/A | N/A | 解析 | **(c) 无害**——纯解析（`:1400-1414`），注释里提到的数值导数只用于验证 |
| E-40 | `estimators/psmatch.py:965-970`（`_hessian`） | N/A | N/A | N/A | N/A | 解析 | **(c) 无害** |
| E-41 | `estimators/discrete.py:3503-3559`（`_ordered_hessian`） | N/A | N/A | N/A | N/A | 解析；`:3512-3517` 明说数值 Hessian `epsilon=1e-4` 时 e(V) 差 4e-6、`1e-6` 时差 2.6e-4 | **(c) 已正确**（这是把数值版**换掉**的成功案例） |
| E-42 | `estimators/discrete.py:742-756`（`_gradient_vector_removed`） | N/A | N/A | N/A | N/A | 已撤下 | **(c) 无害** |
| E-43 | `estimators/panel_dynamic.py:503-530` | N/A（`:507-517` 改为**解析** Windmeijer 修正；`:503-506` 的"有限差分"是**历史注释**） | N/A | N/A | N/A | 解析 | **(c) 无害**——注释与代码不一致（注释说"Built by finite differences"，代码是解析求和 `:521-530`），建议清理但无精度后果 |
| E-44 | `estimators/tseries.py:484` / `:495-506`（`ARIMA` 非 diffuse） | **绝对常数 1e-4** | C2 | 无 | 是 | 1.3(b)：`|ℓ|`~1e2 → 2e-8 地板；`sigma2` 元素若 ≪1e-4 会被扰动相对放大 | **(a) 中**——ARIMA 的全部 SE（`:511`） |
| E-45 | `estimators/tseries.py:681` / `:691-703`（`ARIMA` diffuse） | 同 E-44 | C2 | 无 | 是 | 同 E-44 | **(a) 中** |
| E-46 | `estimators/tseries.py:6394` / `:6403-6415`（`arch, archm`） | **绝对常数 1e-4** | C2 | 无 | **是，且严重**：`omega` 典型 1e-4~1e-6 | `omega=1e-5` 时相对扰动 10 → 完全失真 | **(a) 高**——`arch ... archm` 的 SE（`:6420-6429`） |
| E-47 | `estimators/tseries.py:6739` / `:6748-6760`（`arch` 家族一般路径） | **绝对常数 1e-4** | C2 | 无 | **是，且严重**：`omega`、`ab`(alpha/beta/gamma) 都是 1e-2~1e-6 量级 | 同上 | **(a) 高**——`arch`/`parch`/`tarch`/`saarch`/`nparch`/`pgarch` 的全部分布 SE（`:6765`） |
| E-48 | `estimators/tseries.py:7543-7597`（`_opg_covariance`，步长 `:7582`，差分式 `:7587`） | `max(1e-8, 1e-5·\|θ\|)` | C | 无 | 是（同 E-47） | `:7552-7556` 自报 4e-5 相对，与规则自洽；`:7090-7099` 显示**通常不进入**（`exact_se` 优先） | **(c) 大多不可达 / (a) 兜底时中** |
| E-49 | `estimators/tseries.py:7520` / `:7494-7498`（`_stata_garch_loglik` 的 `score`，`want_score=True`） | 验算：`_stata_garch_optimize` 走的是**解析 score**（传给 BFGS 的 `jac=gradient`）；`:7495` 明确 `want_score=True` | 解析 | N/A | N/A | N/A | **(c) 无害** |

### 2.3 其它（数据生成、显示、结构性量）

| # | file:line | 说明 | 风险 |
|---|---|---|---|
| O-01 | `varbasic.py:1403-1435`（`_gradient`）；步长 `:1422` `epsilon=1e-7`，差分式 `:1434` | **绝对常数 1e-7**，C，无 R1；`:1416-1418` 声称"exact enough here because the function is a polynomial in the coefficients" | **(a) 中**——`irf_table` 的 CI 带（`:1263`、`:1286-1291`）。**该声称不成立**：多项式只保证"中央差分对二次以内精确"，IRF 是伴随矩阵的幂 `A^step`，是**高阶**多项式，h² 项不为零。且 `1e-7` 对 `|coef|~1e-2` 是 1e-5 的相对扰动的量级其实还行，但 `varbasic.py:1240-1243` 自承带宽路径对 k>1 本来就是坏的 |
| O-02 | `varbasic.py:1263` 调用处 → O-01 | 同上 | 同上 |
| O-03 | `estimators/quantile.py:832` `threshold = sqrt(eps)` | 不是导数步长，是 LAD 的求解容差 | **(c) 无害** |
| O-04 | `estimators/rdbwselect.py:110` `tolerance_eps = sqrt(eps)`；`estimators/_rdbwselect_core.py:137` `eps = sqrt(finfo.eps)` | 同上，求解容差 | **(c) 无害** |
| O-05 | `estimators/rdrobust.py:793-856`（`difference` 变量）/ `:1188-1189`（`difference = fit_response - neighbour_mean`） | 名称里的 "difference" 是**估计量的差分（neighbour differences）**，不是数值微分 | **(c) 无害** |
| O-06 | `estimators/synth.py:76-115`（`SynthResults`）/ `synth.py:80-83` | `synth` **没有**系数向量、没有 VCE、没有自由度；全文件 grep `_numerical_gradient|hessian|jacob|1e-[0-9]+ *\*` 无命中 | **(c) 无命中** |
| O-07 | `estimators/synth2.py` | 同上，无数值导数 | **(c) 无命中** |
| O-08 | `vce/*.py`（`cluster.py`/`hac.py`/`robust.py`/`ssc.py`） | grep `step|epsilon|gradient|numerical` 仅 `cluster.py:159` 一句正文；VCE 全部基于 analysts 已给的 score/bread | **(c) 无命中** |
| O-09 | `estimators/systems.py:885-903`（`_system_score`） | 解析（`:899-902` 是 `precision[i,j]*residuals[j]` 的显式和） | **(c) 无害** |
| O-10 | `estimators/iv.py` / `estimators/panel_iv.py` / `postestimation/suest.py:217` | 走 linearmodels / 解析 score；grep `1e-[0-9]+ \* \|numdiff|approx_` 无命中 | **(c) 无命中** |
| O-11 | `estimators/discrete.py:232-306`（`_mlogit_free_scores` / `_mlogit_opg_covariance`） | 解析 | **(c) 无害** |

---

## 3. 已经正确、不需要改的位置

以下位置**不要动**。证据是读到的步长规则本身，不是"测试通过"。

### 3.1 `postestimation/margins.py`（参考标准）

- `:606` `_COVARIATE_STEP = 3.0 * eps**0.25`、`:607` `_PARAMETER_STEP = eps**(1/3)`；`:610-615` 乘 `max(1,|v|)`；`:618-621` `_richardson = (4·first_half − first)/3`；`:944-997` 两级差分。`h` 参数若被显式给出（`:951-952`、`:993-994`）会**绕过**自适应步长——那是调用者自负，不是缺陷。
- 精度声明与规则一致：`:549-550` 写的就是 `eps^(1/4)*max(1,|value|)` + Richardson；`:556-557` 的实测扫描与 1.3(a) 同向。
- `:2183`+`:2197` 的第二条数值路径复用同一对函数，**不存在两套规则**（`:2181-2182` 的注释正是为此）。

### 3.2 `estimators/discrete.py:2566-2585`（NB1 观测信息）

步长 `1e-6 * np.maximum(np.abs(theta), 1.0)`（`:2575`），**C 格式**，差分对象是 `_nb1_score`（**解析** score）。一阶差分的误差是 `ε·|s|/h` + `h²·s'''`，`:2571` 声明 "accurate to about eps/h rather than eps/h^2"，与规则一致。**无需 Richardson**：Richardson 对一阶差分消的是 h² 项，这里 h²=1e-12 已远小于 ε/h≈2e-10，加了反而放大舍入（1.3(a) 表格第 5 行实测：ε^(1/3) 步长配 R1 反而从 5.7e-12 退到……不，是 `ε^(1/3)` 无 R1 的 8.4e-7 被 R1 降到 5.7e-12，而 `1e-6` 本身已是 2.3e-8，R1 再降到 2e-10——**两者都能救，但 `1e-6` 无 R1 的 2.3e-8 已是 eps/h 的量级**）。

### 3.3 `estimators/least_squares.py:91-170`（`calibrated_hessian`）

- 候选步长表 `:95` `(1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5)`，每个 h 都做 h 与 h/2 两档（`:148-149`），用 `err = max|H_h − H_{h/2}|/max(1,|H_h|)`（`:155-156`）选择，取**第一个局部最小**（`:157-161`），并返回该对的 Richardson 外推（`:162`）。
- 这是**自适应步长 + Richardson**，正是本缺陷类的正确形态；且 `:118-122` 明确记录了"无条件外推会更差"（h=1e-4 时 se(/lnsig2u) .68327329 反而坏于 .68327458）——这个反例与本审计 1.3(a) 的"ε^(1/5)+R1 反而退化"是同一现象，说明作者已经踩过坑。
- 调用者：`panel_nonlinear.py:250-256`（`_covariance`）。**不要**把 `_covariance` 换回 `_numerical_hessian`（后者是固定 1e-5，`:191`）。

### 3.4 `estimators/discrete.py:767-795` + `counts.py:905`（`_richardson_hessian`）

步长**绝对常数** `step=4e-4`（`:768`），两档 `4e-4` 与 `2e-4`（`:791-792`），`ratio=2` 的 R1（`:794`），对称化（`:795`）。`approx_hess` 传标量 epsilon 时是绝对步长（1.3(d) 已核源码），所以这真的是"大固定步长 + R1"；`:782-786` 的实测（4e-4→1e-7，1e-4 时舍入占优 6e-6）与 1.3(b) 的地板表（4e-4 时 1.4e-9，1e-4 时 2.2e-8）**同向**。对 `zip`/`ztp` 的参数量级（β~1、`lnalpha`~0）绝对步长 4e-4 不产生"小参数被过度扰动"，因为扰动的是 `lnalpha` 而不是 `alpha`。**正确。**

### 3.5 `estimators/limited.py:4011-4042`（`heckman, ml` 非加权 information）

`:4031` 步长 `1e-6·max(1,|θ|)`，**C**，差分对象是 `_heckman_ml_gradient`——它是 `_heckman_ml_row_scores` 的**列和**（`:3171-3173`），纯解析。`:4020-4030` 的实测扫描（1e-4→5.0e-6，1e-6→0.0 即"精确到 Stata 17 位"）**与"一阶差分误差 ~ ε/h"的机制自洽**：θ 元素 O(0.05-2)，`|θ|=0.0471` 的 `/lnsigma` 步长仍是 1e-6（相对扰动 2e-5），但一阶差分没有 h² 放大，ε/h=2e-10 就是地板。**在这个模型上是正确的。**（同一文件里 `:4905`/`:3828` 的加权分支则不是，见 4.2 与 4.3。）

### 3.6 `estimators/limited.py:5185-5212`（`etregress, ml` 非加权 / poutcomes）

差分对象是**解析**的 `_etregress_ml_row_scores` / `_etregress_poutcomes_row_scores`，C 格式，`:5204` 声称 2.5e-8——与"一阶差分 ε/h"一致。`:5200-5203` 还记录了"单侧→中央→5.6e-6→2.5e-8，且减半步长严格减半误差"的判据，这是本仓库判"截断 vs 舍入"的标准手法，可信。

### 3.7 `estimators/tobit.py:1235-1299`（`_information`）

**纯解析** Hessian（`:1273`、`:1290-1296` 全是闭式项）。`tobit.py:511-512` 的数值梯度/Hessian 只用于 Newton 步（`:510-524`），不进 e(V)。**正确。**

### 3.8 `estimators/discrete.py:3503-3559` + `:3677-3690`（有序模型 Hessian）

`_ordered_hessian` 是解析式（`:3527-3558`）；`:3512-3517` 记录了为什么把 statsmodels 的 `epsilon=1e-4` 数值 Hessian 换掉（1e-4 差 4e-6，1e-6 差 2.6e-4——**这正是"小步长舍入爆炸"的教科书例证**）。**正确。**

### 3.9 `estimators/nonlinear.py:1456-1481`（`frontier_exponential_information`）

步长 `1e-6·max(|θ|,1)`（`:1470`），**C**，差分对象是**解析**的 `frontier_exponential_gradient`。`:1465` 的 "converges as eps/h rather than eps/h^2" 与规则一致。**规则正确**（但见 5.2：当前无调用点）。

### 3.10 `estimators/chain` 里的纯解析路径（无需差分）

`psmatch.py:956-970`（`_score`/`_hessian` 闭式）、`treatreg_effects.py:1362-1414`（`_jacobian` 闭式）、`systems.py:885-903`（`_system_score` 闭式）、`counts.py:232-306`（`_mlogit_free_scores` 闭式）、`discrete.py:2526-2563`（`_nb1_score` 闭式）。**都不要改。**

### 3.11 `postestimation/nonlinear.py` 的新解析梯度（`_Dual`）

`:294-303` `_Expression.derivative`、`:305-345` `_differentiate`、`:348-433`（规则表）、`:749`（`_Constraint.gradient` 对两侧分别求导再相减，且注释 `:746-747` 明确**不能**用 `_gradient` 走数值兜底）、`:860`（`nlcom` 直接用 `function.derivative`）。**这是正确形态（解析/机器精度），不需要改。** 需要处理的是残留的数值兜底（4.1）。

---

## 4. 高风险清单（按影响排序）

排序列：先看是否直接进入**上报统计量**，再看误差是否**系统性**（影响所有样本、不随机抵消）。

### 4.1 【P-02】`postestimation/nonlinear.py:479-537` 的数值兜底仍带着已判死的步长规则

- **位置**：`_gradient`（`:479-500`）在 `function` 不是 `_Expression` 时转 `_numeric_gradient`（`:500`）；后者步长 `delta = step * max(1.0, abs(params[index]))`（`:520`），差分式 `:526`，无 R1，`_GRADIENT_STEP = 1e-6`（`:103`）。
- **为什么现在不出错**：`nlcom` 用 `:860`、`testnl` 用 `:749`，二者都直接走解析式，`_gradient` 在模块内**没有调用者**（grep `_gradient(` 只命中定义与 `:500`）。所以这是**死代码**。
- **为什么仍算高风险**：它是"模板代码"。模块 docstring `:21-33` 已经在讲这个缺陷，而 `:509-515` 的 docstring 却**完整保留了缺陷形态**并自认"carries ~6 significant digits, not 15"。两者并存在同一个文件里，下一个人加一个不是 `_Expression` 的 `function`（这正是 `_Constraint` 曾经的处境，见 `:746-747` 的注释）就会静默落回 6 位。
- **最小修复**：删掉 `_numeric_gradient` 与 `step=` 参数，让 `_gradient` 只接受 `_Expression`；或把它降级为纯相对步长 `ε^(1/5)·|x|` 且不设 `max(1,·)` 下限。**不要**把 `margins` 的 `ε^(1/3)·max(1,|x|)` 单独搬过来——1.3(a) 实测它**更差**（8.4e-7 vs 2.3e-8）。

### 4.2 【E-19】`estimators/limited.py:4905-4915` 加权 `etregress, ml` 的 e(V) 仍在"差分两次目标"

- **位置**：`:4905` `steps = 1e-5 * np.maximum(np.abs(theta), 1.0)`；`:4912-4915` 四点二阶差分 `_etregress_ml_row_loglike`（**逐行似然**，不是解析 score）。
- **为什么丢精度**：这是**二阶差分套在一阶数值量上**（外层二阶、内层每行似然都是浮点求和）。合并误差 `≈ ε·|ℓ_row|/Δ²`，`Δ` 是两个 1e-5 步长的乘积 1e-10 → 1.3(b) 表里 `|ℓ|~1e3`、h=1e-5 的地板是 **2.2e-6**。同一文件 `:5164-5178` 已经用**同一个命令的非加权分支**测过这条路的代价：`se(1.t)` 差 −9.8e-4、`se(_cons)` 差 −1.0e-3、`se(/athrho)` 差 −1.0e-3，"each by a DIFFERENT ratio"，换成解析 score 一次差分后降到 ≤2.5e-8。
- **触发条件**：`etregress ..., pweight()` 且 `method=ml`（`:4836` `_fit_pweight_ml`）。任何加权 `etregress` 都会经过。
- **最小修复**：把 `:4905-4915` 换成和 `:5196-5212` 一样的写法——差分 `_etregress_ml_row_scores`（解析）而不是 `_etregress_ml_row_loglike`，步长沿用 `1e-5·max(|θ|,1)`（对解析 score 是一阶差分，误差 ε/h≈2e-11）。

### 4.3 【E-16】`estimators/limited.py:3828-3841` 加权 `heckman, ml` 的 e(V)

- **位置**：`:3828` `steps = 1e-5 * np.maximum(np.abs(theta), 1.0)`；`:3831-3841` 四点差分 `_heckman_ml_row_loglike`。
- **为什么丢精度**：与 4.2 完全同构（外二阶套内逐行似然）；且 `heckman` 的 `select:_cons` 常见 O(0.1) 甚至更小，`|θ|≪1` 时 `max(1,·)` 把相对步长放大到 1e-5/0.1=1e-4。`:4020-4030` 对**非加权**分支测得"嵌套 lnsigma 版本在 1e-6 时是 5.9e-4、且**越小越差**"，正是同一个机制。
- **触发条件**：`heckman ..., pweight()` 且 `method=ml`。
- **最小修复**：同 4.2——改用解析 `_heckman_ml_row_scores` 做一阶差分。

### 4.4 【E-47】`estimators/tseries.py:6739` / `:6748-6760` `arch` 家族的 SE

- **位置**：`step = 1e-4`（`:6739`，**绝对常数**），四点二阶差分（`:6748-6760`），无 R1，`standard_errors` 直接由它反演（`:6765`）。
- **为什么丢精度**：`arch` 的参数里 `omega` 典型 1e-6~1e-4、`arch`/`garch`/`tarch` 系数 1e-2~1e-1。**绝对步长 1e-4 会把 `omega` 扰动 100%~10000% 的相对量**，这不是"截断误差大一点"，而是"这根本不是 `omega` 方向的导数"（边界外的方差路径还会被 `1e12` 惩罚项污染）。二阶差分对 `omega` 方向的二阶差分在 `h=1e-4 ≫ omega` 时是跨过一个强非线性区的差分。
- **注释的可信度**：`:6737-6738` 声称 "three parameters make a central-difference Hessian exact enough"——**该声称与步长规则不一致**（至少 4-5 个参数：`names` 在 `:6767-6780` 最多 5 个；且绝对步长与参数量级无关）。**这把"参数少所以定步长够用"当成了"参数小所以定步长够用"，是两种不同的论证。**
- **最小修复**：改成 `h_j = ε^(1/4)·max(|θ_j|, 1e-3·scale_j)`（或直接复用 `least_squares.calibrated_hessian`），对 `omega` 至少保证 `h/|omega|` 不爆。注意：`_opg_covariance:7582` 的 `1e-5·|θ|`（带 1e-8 地板）是**相对**的，反而是同一文件里正确的那一处。

### 4.5 【E-46】`estimators/tseries.py:6394` / `:6403-6415` `arch, archm` 的 SE

- 与 4.4 同一缺陷、同一文件、同一常数 `step = 1e-4`（`:6394`），只是参数向量固定为 5 元 `(mu, gamma, omega, alpha, beta)`（`:6388`）。`omega` 与 `gamma`（即 `ARCHM:sigma2` 的系数）都可能是 1e-6 量级。`:6427-6429` 还做了 `_report_order` 置换，误差会随置换带到正确的行上。
- **最小修复**：同 4.4。

### 4.6 【E-34 / E-36】`estimators/panel.py:2928` 与 `:3207` 加权 `xtreg, mle` 的 e(V)

- **位置**：`_panel_weighted_re_ml_inference` 的 `step = 1.5e-5`（`:2928`），四点差分 `:2938-2943`，直接变成 `vcov`（`:2952-2956`）；`_mle_variance_component_se` 的 `_h = 1.5e-5`（`:3207`），四点差分 `:3217-3222`，变成 `se_sigma_u/se_sigma_e/se_rho`（`:3239-3253`）与 CI（`:3271-3274`）。
- **为什么丢精度**：**绝对常数**。参数向量是 `(vu, ve, beta)`，含截距与斜率——在 `auto` 这类数据上价格系数可以到 3e-5（`weighted.py:188-189` 就在讲这个例子），此时 `h/|β| = 1.5e-5/3e-5 = 0.5`，**一步跨过半条样本**。`:2923-2927` 的注释把关切的理由写成"weights grow → smaller step"，方向对（这确实要求一个**绝对**尺度的约束），但没有给"β 很小"的第二个约束。
- **注释可信度**：`:3000-3001` 说"verified against statsmodels to 2.8e-13"——那是**似然值**的验证，不是 Hessian 的；`:3011-3012` 说"agree with Stata to the printed precision"——在 `beta` 参数量级不极端的 fixture 上可以成立，但不是步长规则能保证的。**未在极端量级数据上测定**。
- **最小修复**：`h_j = ε^(1/4)·max(|θ_j|, 1e-12)`（对 `vu/ve` 这两个必须为正的量单独用相对步长），或直接复用 `calibrated_hessian`。

### 4.7 【E-07】`estimators/panel_nonlinear.py:4244-4252` + `:4538-4540` `xtnbreg, re` 的 e(V)

- **位置**：`_objective_gradient`（`:4244-4252`）步长 `1e-5 * max(abs(point[index]), 1.0)`（`:4250`）；外层再对它做四点差分（`:4538-4540`）；`covariance = inv(hessian)`（`:4543`）。
- **为什么丢精度**：**二阶差分套一阶差分**，双重舍入。`:4528-4530` 的注释写 "the step is chosen relative to each parameter"——`max(abs(point[index]), 1.0)` 对小参数**不是**相对步长（1.0 的下限让 `β=0.05` 得到 1e-5 而非 5e-7）。另外 `/ln_r`、`/ln_s` 起点是 `ln(100)=4.6`（`:4345`），步长 4.6e-5，二者量级不同但都是"绝对下限"驱动的。
- **最小修复**：外层用 `calibrated_hessian`（同文件 `_covariance:250-256` 已经在用它），把 `_objective_gradient` 整个删掉。

### 4.8 【E-38】`estimators/teffects_ra.py:424` / `:429` `teffects ra` 的 ATE 标准误

- **位置**：`_step = 1e-7`（`:424`），**单侧**前向差分 `(moments(θ+h) − base)/h`（`:429`），`base = _g.mean(axis=0)`（`:425`）。
- **为什么丢精度**：单侧一阶差分的截断误差 **O(h)** = 1e-7，舍入 `ε·|ḡ|/h` ≈ 2.2e-16·|ḡ|/1e-7。两者在 `|ḡ|~1` 时都约 1e-7 → **约 7 位**，刚够，但没有余量；且 `_step` 是绝对常数，`tau`/`po0`/`beta` 都按绝对量扰动。本仓库已在 `limited.py:5200-5204` 判过"单侧 → 中央"的收益（5.6e-6 → 2.5e-8）。
- **最小修复**：把 `:429` 改成中央差分（`_moments(θ+h) − _moments(θ−h))/(2h)`），`_step` 改 `1e-5·max(1,|θ_j|)`。

### 4.9 【E-01 / E-02 / E-14 / E-22 / E-24】仍以固定 `1e-5`/`1e-4` + `max(1,|x|)` 做**二阶**差分的位置

按影响从高到低：

| 位置 | 受影响的上报量 | 现状精度（依 1.3(b)(c)） | 最小修复 |
|---|---|---|---|
| `least_squares.py:88`+`:197-199`（被 `limited.py:484-485`、`discrete._ModelMixin.hessian`、`nonlinear`/`panel_nonlinear` 的 `_numerical_hessian` 共用） | 任何走 `_score is None` 分支的 `e(V)` | `|ℓ|~1e2-1e3`、h=1e-5 → **2e-6 地板**（实测 6e-7~9e-8） | 默认改走 `calibrated_hessian`；或把 `HESSIAN_STEP` 改 `4e-4` 并加 R1（1.3(c) 实测 7.3e-10） |
| `limited.py:1018`（`truncreg/intreg` 加权 bread） | 加权 `truncreg`/`intreg` 的 e(V) | 同 E-01 | 同上 |
| `weighted.py:407`（加权 `mlogit` e(V)） | `mlogit [pw]` 的 SE | 注释实测 1e-4 时最优（0.3556611），但 `max(1,|x|)` 对 0 类/1 类虚拟变量退化为绝对步长 | 改 `calibrated_hessian`（或保留 1e-4 + 加 R1） |
| `weighted.py:371`（加权 meat） | `mlogit/ologit/oprobit` 的稳健 SE | 一阶，`1e-6` → 7e-7 量级 | 改纯相对 `ε^(1/3)·\|θ\|`（无 `1` 下限） |
| `panel_nonlinear.py:191`（默认 1e-5） | 若将来有人绕过 `_covariance` 直接调它 | 同 E-01 | **删掉这个包装函数**，只留 `_covariance` 的 `calibrated_hessian` |
| `nonlinear.py:1044`（`nl` 的 J） | `nl` 的 e(V) | 注释实测 1.4e-12（在 fixture 上）；`|{b}|≪1` 时退化 | 改成 `h_j = ε^(1/5)·max(|p_j|, 1e-8·‖p‖∞)`（纯相对 + 极小地板），并同步 `:690` 的噪声地板公式 |
| `nonlinear.py:1296`（`frontier_scores`） | `frontier` 的 `vce(opg)`/`vce(robust)` | 一阶、`|θ|=1e-3` 时相对扰动 1e-3 | 改纯相对 |

### 4.10 【E-44 / E-45】`estimators/tseries.py:484`、`:681` ARIMA 的 SE

- 绝对常数 `step = 1e-4`（`:484`、`:681`），四点二阶差分，无 R1。`ARIMA` 的参数是 `ar.Lk`（典型 |φ|≤1，可到 0.01）与 `sigma2`（可到 1e-4 以下）。对 `sigma2≪1e-4` 的序列，`:482`/`:678` 的绝对步长会跨过 `sigma2` 本身。
- **最小修复**：同 4.4。注意 `:509`/`:706` 用的是 `pinv` 兜底而不是报错，坏 Hessian 会静默变成"看起来合理"的 SE。

### 4.11 【P-05】`postestimation/irf_graph.py:579` IRF 的 SE

- 步长 `1e-7 * max(abs(beta[position]), 1e-4)`（`:579`），C，无 R1；结果经 `:604-606` 变成 `stderr`。
- **为什么有风险**：`1e-4` 下限把滞后系数 0.01-0.05 的相对扰动放到 2e-3~1e-2；`_ma_path` 是幂运算，h² 项不消失。**注意**：这个文件与 `varbasic.py:1403` 是**两套实现**，`varbasic._gradient` 用 `1e-7` 绝对（`:1422`），`irf_graph` 用 `1e-7·max(|β|,1e-4)`——两处规则**不一致**，其中至少一处是错的。
- **最小修复**：统一走同一函数，并加 R1。

---

## 5. 未覆盖

以下为本次**没有**得出结论的部分，明确列出以免读成"已确认无问题"。

### 5.1 未实测的数值声称

- 所有"预计精度"列里带"实测"的条目都是 1.3 节的**合成模型**（解析 Hessian 已知）。**没有**在真实 Stata 输出上逐条复现 E-04、E-06、E-13、E-22、E-26、E-28 的精度——这些条目的风险等级是按**步长规则的机制**推的（一阶 vs 二阶、有无 R1、`max(1,·)` 是否会激活），不是按逐例比对。凡文中写"未测定"处均未测。
- `estimators/tseries.py` 的 `arch` 家族（4.4/4.5）：**没有**用真实 `arch` 数据构造 `omega=1e-5` 的案例来量化误差，只给出了机理论证与"绝对步长 vs 参数量级"的对照。这是本报告**最需要在真实数据上补测**的一条。
- `estimators/panel.py:2928`/`:3207`（4.6）：**没有**找到"β 的量级 ≪ 1.5e-5"的真实 fixture；`auto` 的价格系数 3e-5 只是量级参考。

### 5.2 代码路径的不可达性未完全验证

- `postestimation/nonlinear.py:503-537`（P-02）：据 grep 是死代码，但**没有**跑测试确认"没有任何测试/调用者通过 `_gradient` 传入非 `_Expression` 的可调用对象"。
- `estimators/nonlinear.py:1456` `frontier_exponential_information`：grep 只命中定义，**没有**确认它是否是被 __init__ 导出的公开 API（若是，删/改需走破坏性变更流程）。
- `estimators/discrete.py:2816`（NB2 的 `(phi,phi)` 元）：**没有**确认 `_nb2_analytic_information` 的调用点是否真的在 e(V) 路径上（只在 `:2767-2768` 看到"与工作路径的 information 矩阵一致"的说法）。

### 5.3 未覆盖的文件（grep 无命中，但只做了 grep 级确认）

`estimators/` 下的 `did.py`、`hdfe.py`、`linear.py`、`newey.py`、`nnmatch.py`、`prais.py`、`quantile_boot.py`、`rdbandwidth.py`、`rdbwdensity.py`、`rddensity.py`、`rdmc.py`、`rdmcplot.py`、`rdms.py`、`rdplot.py`、`rdrandinf.py`、`rdrbounds.py`、`rdsensitivity.py`、`rdwinselect.py`、`resample.py`、`survey.py`、`xtunitroot_*.py`；`postestimation/` 下的 `auc.py`、`contrast.py`、`dfgls.py`、`kpss.py`、`linktest.py`、`modeltests.py`、`vargranger.py`、`varsoc.py`、`vecrank.py`、`varstable.py`、`vecstable.py`、`varwle.py`、`varlmar.py`、`weakrobust.py`、`xtoverid.py` 等。对这些文件只做了
`1e-6|1e-5|1e-7 * max(...)`、`_numerical_gradient`、`numerical`、`approx_hes*`、`central difference`、`eps ** (`、`step =` 六组模式 grep，**没有**逐个读完。`rdsensitivity.py` / `rdbwdensity.py` 里可能存在"用数值差分求带宽"的路径（属于算法差分而非舍入步长），**未细查**。

### 5.4 与本次缺陷类无关但同文件的风险

- `varbasic.py:1240-1243` 自承"band path 对 k>1 本来就是坏的"，`varbasic.py:1248-1300` 的 CI 因此对多变量 VAR 不可用——这不是步长问题，但会掩盖 O-01 的步长问题。
- `panel_nonlinear.py:3996-3997` 有一行**完全重复**的 `covariance = _covariance(negative, theta, command="xtpoisson, re")`，即 `_covariance` 被调了两次（`calibrated_hessian` 内部要算 7×2 个 Hessian，代价翻倍）。无精度后果，纯浪费，顺带记录。
- `estimators/panel_dynamic.py:503-506` 的注释说 Windmeijer 项"Built by finite differences"，而 `:507-530` 的实现是**解析**的——注释误导，但无精度后果（O-43）。

---

## 附：本次审计的判据速查

1. **一阶差分**（差分对象是解析 score/梯度）：误差 `ε·|φ|/h + h²φ'''/6`。最优 `h ~ ε^(1/5)`；若再叠 R1 则应取**更小**的 h 或**更大**的 h（渐进定理：1.3(a) 表第 7 行显示 `ε^(1/5)+R1` 反而退到 4e-5，因为 `ε^(1/5)` 已在舍入区）。**只要 `h` 落在此区，`max(1,|x|)` 的下限对 `|x|≪1` 是致命的；对 `|x|≳1` 无害。**
2. **二阶差分**（Hessian，差分对象是目标或解析 score）：误差 `ε·|φ|/h² + h²φ''''/12`。最优 `h ~ ε^(1/4) ≈ 1.2e-4`。**`h=1e-5` 或更小一定落在舍入区**（1.3(b) 地板 2e-6），`h=1e-6` 更是灾难（实测 7.6e-5）。凡出现 `1e-5`/`1e-6` 做**二阶**差分且**不**做 `calibrated_hessian` 式标定的位置，都在 4.9 里。
3. **绝对常数步长**在"参数量级跨若干数量级"的模型里必然出错：`arch` 的 `omega`（4.4/4.5）、`xtreg,mle` 的 β（4.6）、`teffects ra` 的 β（4.8）。
4. **单侧**差分在本仓库已被自身证据判死（`limited.py:5200-5204`）；现存单侧只剩 `teffects_ra.py:429`。
5. **`approx_hess(epsilon=h)` 的 h 是绝对步长**（1.3(d) 已核 statsmodels 源码）——凡以"相对步长"思路调用它的地方，语义都是错的。
