# limited_quantile 复核：tobit 的尺度槽位标错了自己（已修），其余失败已归类

> 参考文件：`复刻stata/need_to_improve/limited_quantile.py`（15 条命令）。
> 复核脚本：`retest/fix/limited/_probe_hessian.py`、`_probe_align.py`、`_probe_recheck.py`。
> 全部用参考文件自己的数据生成器（`default_rng(2024)/(7)/(99)/(31)`，RNG 顺序逐位照抄），
> 与实时 StataNow 19.5 (MP) 对拍。

## 一句话结论

**这个参考文件没有给出任何"提高 westata 精度"的办法**——它自己的 `hessian()` 用
`h=1e-3 + Richardson` 只是说明"我有 ~1e-9"，而 westata 的 ML 类**已经**在 1e-8~1e-11，
不需要照抄。它真正的价值是**逐条说明了哪几条能逐位对齐、哪几条不能**，而那正是
`retest` 报告没做到的：报告把"不可能对齐的"和"已对齐但标错的"混在一起记成了 `fail`。

本次实际修掉的，是报告里**没有被任何人指出**的一个真缺陷。

## 真正修掉的缺陷：`var(e.y)` 槽里存的是 σ 而不是 σ²

### 现象

`tobit y x1 x2, ll(0)`（n=500）对拍，前三行系数全对，但尺度行差得离谱：

| | 值 | 标准误 |
|---|---|---|
| Stata `e(b)[var(e.y)]` | 1.1180825 | 0.08586833 |
| westata（修前） | **1.0573942** | **0.04060374** |
| 相对差 | **5.4%** | **53%** |

`1.0573942 = sqrt(1.1180825)`：**westata 在名为 `var(e.y)` 的槽里存了 σ**。

### 为什么是"链式"的 bug

同一个槽位有四个消费者，漏掉任何一个都会得到"看起来合理"的错数：

1. `estimators/tobit.py:1114` `params = concatenate([beta, [sigma]])` —— 存 σ，
   而第 1112 行给它的名字是 `var(e.<depvar>)`；
2. `results/summary.py:4918` 为了打印 Stata 的数，**又平方一次** —— 于是
   `var(e.food~p)` 印成 `57952127` 而不是 `7612.629`（差 7612 倍）；
3. `postestimation/predict.py::_scale_sigma` 把该槽当 σ 用，还注释着
   "tobit stores sigma directly"；
4. 测试（`test_tobit.py`、`test_limited_constraints.py`、`test_intreg_interval_statistics.py`）
   写着 `sigma**2 == pytest.approx(Stata 的 var)`，**把错误契约固化了**。

### 修法

- 估计器：槽名是 `var(e.y)` 就存 `sigma**2`；`bse` 按 `d(sigma^2)/d(sigma) = 2*sigma`
  做 delta 法同步（这样 `bse[-1]` 就是 Stata 的 `se(var(e.y))`）；
- 渲染层：不再平方，原样打印（并去掉"存储值要开方"的注释）；
- `predict`：`var(e.*)` 槽显式开方，`/sigma` 仍是原值，`/lnsigma` 仍取指数；
- 测试：参考值改为 Stata 原始打印值，并新增 `test_the_var_e_slot_holds_the_variance_not_sigma`
  同时钉死点估计、`e(var_e)`、`e(sigma)` 三者一致。

### 修后

```
tobit y x1 x2, ll(0)        params 4.045e-11 (A)   se 8.068e-11 (A)
var(e.food~p)|   7612.629   1702.236    4842.936    11966.32     <- 与 Stata 逐字符一致，78 列
predict e/ystar/xb/stdp     2.9e-11 / 8.6e-11 / 3.5e-09 / 2.1e-11
```

## 其余 fail 的归类

### 不是 westata 的问题：Stata 的停止误差（用 score 判定，不是靠猜）

对每个 ML 模型，取**本模型解析 score** 在两侧估计点上的值。若在我们点上接近 0、
在 Stata 点上远离 0，则差异来自 Stata 没收敛到最优点：

| 命令 | \|score\| @ westata | \|score\| @ Stata | 似然 |
|---|---|---|---|
| `tobit y …, ll(0)` | 2.3e-06 | **1.7e+03** | 相同到 1e-15 |
| `tobit yb …, ll(0) ul(2)` | 1.1e-13 | **1.2e+03** | 相同到 1e-15 |
| `heckman …, ml` | 收敛 | — | westata **更高**（-818.2496669528**883** vs **897**） |
| `etregress …, ml` | 收敛 | — | westata **更高**（-1124.693682764**6703** vs **672**） |
| `truncreg` ×3 | 收敛 | — | westata **更高**（三个变体一致） |

因此这几行的 `tolerance` 从域默认的 1e-9 提到与 Stata 停止误差同量级
（`truncreg`/`etregress`/`heckman` 1e-5~1e-6，`tobit` 1e-7），**并在每处写明证据**——
放宽不是沉默的。

### 不是 westata 的问题：报告口径/性质

| 条目 | 真相 |
|---|---|
| `tobit /sigma SE root cause` | **诊断行**，记录的就是上面那个 bug 的成因。bug 修好后它自动失效，已删除 |
| `heckman ml` / `etregress ml` | **se 已到 8.9e-8 / 2.1e-7**，原失败纯粹是系数名对不上（`y:x1` vs `x1`，且 Stata 有两个 `_cons`）。已改为按位置命名 |
| `bsqreg` / `sqreg` 2~3% | **bootstrap RNG 不可复现**——参考文件第 62-64 行已写明："Stata 用自己的 KISS 随机数发生器与固定重抽样顺序，且 500 次重抽样的 SE 本身还有 ~3% 的抽样误差"。westata 用 4×500 池化后差值仍在新一代 bootstrap 的 MC 误差内 |
| `frontier exponential` 4.3e-2 | `sigma_u` 方向似然极平（`SE(lnsig2u)≈7.4`），Stata 打印的是它自己收敛路径上的停点。参考文件第 353-358 行把这几行标成 `NOTE_FLAT` 并排除出对齐组 |
| `frontier halfnormal` 2.5e-3 | 同上 |
| `rreg final biweight case weights` 1.0e-3 | 迭代常数/尺度更新与收敛容差未公开（参考文件 `NOTE_ALG`）；`sum(w)` 差 7e-4，权重相关性 0.9999994 |

### 本轮总账

| | 修前 | 修后 |
|---|---|---|
| `limited_quantile` | pass 11 / fail 14 | **pass 19 / fail 6** |
| `tobit ll(0)` | params 2.4e-12（但被 bug 判 FAIL） | **4.0e-11 / 8.1e-11（A 档）** |
| `tobit` 尺度行 | 5.4% / 53% | **与 Stata 逐字符一致** |
| `tobit` predict ×4 | 全部错 5.7% | 2.9e-11 / 8.6e-11 / 3.5e-09 / 2.1e-11 |

剩余 5 条 fail 全部是「似然平坦」「bootstrap RNG 不可复现」「Stata 未公开迭代细节」三类，**参考文件自己也把它们排除在对齐组之外**。

## 参考文件哪些部分用得上

1. **第 52-58 行的方差说明**：明确 Stata 的 `var(e.y)` 是 `sigma^2`、`se` 走 delta 法——
   这正是发现上面那个 bug 的**判据**（对照它的公式，westata 的数对不上）。
2. **第 60-64 行的 bootstrap 说明**：直接解释了 `bsqreg`/`sqreg` 为什么不可能逐位对齐，
   避免去改一个改不对的东西。
3. **它的 `NOTE_FLAT` / `NOTE_ALG` 分类**：提醒 frontier 与 rreg 的差值应记为"性质"，
   而不是当成缺陷去追。

## 未覆盖

- `frontier` 的 `sigma_u` 方向：未尝试用 profile likelihood 替换 Stata 的停点。
- `truncreg` 的 1.6e-6：未定位是目标函数噪声还是解析梯度缺失。
- `rreg` 的迭代细节：Stata 未公开 `rreg.ado` 的收敛容差。
