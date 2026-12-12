# linear_iv 参考文件复核：westata 已无精度可提升，5 条「失败」全是口径标错

> 参考文件：`复刻stata/need_to_improve/linear_iv.py`（6 条命令）。
> 复核脚本：`retest/fix/ivar/_probe_areg.py`、`_probe_compare.py`、`_probe_iv.py`。
> 全部用参考文件自己的数据生成器（`default_rng(20261024)`，RNG 调用顺序逐位照抄），
> 与实时 StataNow 19.5 (MP) 对拍，**不使用**仓库既有 fixture 作结论。

## 结论先行

**westata 在这 6 条命令上已经是对 Stata 的机器精度复刻，本轮没有可提升的精度。**
`retest/domains/linear_iv/summary.json` 里那 5 条 `fail` 全部是"拿 westata 的 A 口径去对
Stata 的 B 口径"，不是实现缺陷。参考文件最大的价值恰恰是**写明了这些口径**，
照它的口径一比，差异就消失了。

## 逐条复核

### 7c `areg ... vce(cluster gid)` vs FEOLS —— 口径错配（不是缺陷）

参考文件 35-38 行给出归因：areg 的 K 含 13 个吸收虚拟变量（K=16），
reghdfe 因 FE 嵌套于聚类而计 K=3，故 SE 比值恒为 `sqrt((N-3)/(N-16))=1.05111`。

实测（同数据、同命令、实时 Stata）：

| 来源 | x1 系数 | x1 的 cluster SE |
|---|---|---|
| Stata `areg` | 1.95699309 | 0.05512531 |
| **westata `Areg`** | 1.95699309 | **0.05512531** |
| Stata `reghdfe` | 1.95699309 | 0.05244470 |
| **westata `RegressHighDimFixedEffects`** | 1.95699309 | **0.05244470** |

- westata 的 `Areg` 对 Stata `areg`：系数 **1.13e-15**，SE **1.39e-14**（含 `_cons`）。
- westata 的 FEOLS 对 Stata `reghdfe`：系数 **9.38e-16**，SE **7.94e-16**。
- SE 比值：Stata 1.0511130813 / westata 1.0511130813 / 理论 sqrt(137/124) 1.0511130813，
  **westata 与理论偏差 0.00e+00**。

域报告把 `Areg` 拿去和 **FEOLS** 比，而这是两个不同命令（Stata 自己两者也差 5.11%），
所以那条 `fail` 应在报告里改成"areg vs reghdfe 口径差，两侧各自达标"，不算实现问题。

### 10d / 11d / 12c `vce(robust)` vs `HC1` —— 映射标错

参考文件 48-51 行写明：Stata `vce(robust)` **是 HC0**，不加 `N/(N-K)`；
记录到的 1.0109 正好是 `sqrt(140/137)`。

`iv.py` 的模块文档早就是这么写的（`HC0` = `vce(robust)`，`HC1` = `vce(robust) small`）。
域报告自己也有 `10c/11c/12b`（用 HC0）**通过**，只是 `10d/11d/12c` 仍用 HC1 对无 small 的
Stata 输出。实测（本轮）：

| 规格 | 系数相对差 | 标准误相对差 |
|---|---|---|
| 2SLS `vce(robust)` ↔ HC0 | 2.64e-15 | 6.10e-15 |
| 2SLS `vce(robust) small` ↔ HC1 | 2.64e-15 | 6.04e-15 |
| LIML `vce(robust)` ↔ HC0 | 1.55e-15 | 7.32e-16 |
| LIML `vce(robust) small` ↔ HC1 | 1.55e-15 | 6.04e-16 |
| GMM `vce(robust)` ↔ HC0 | 2.20e-16 | 8.15e-16 |
| GMM `vce(robust) small` ↔ HC1 | 2.20e-16 | 5.76e-16 |

### 11f `ivregress liml ..., vce(cluster gid) small` —— 复核一开始也测错，已澄清

第一次用 `cov_type="cluster"`（**不传 ssc**）去对 Stata 的 `small`，得到 4.33% 的差，
看起来像缺陷。实际是**我漏了 `small`**：在 westata 里 `small` 走 `ssc=SSC(adj=True)`。

补上后：**se 相对差 8.68e-16**。

期间还确认了一件事（参考文件 44-47 行提到的 κ）：Stata 的 clustered LIML 三明治面包
用的是 **A_κ = (X'(I−κM_Z)X)^−1**，不是 A_1。手算对照：

| 面包矩阵 | x1 的 SE | 对 Stata 相对差 |
|---|---|---|
| A_κ（westata/Stata 采用） | 0.05339514 | 1.30e-16 |
| A_1 | 0.05340205 | 1.30e-04 |

westata 走 linearmodels 的 `ClusteredCovariance(kappa=...)`，选的是 A_κ，正确。

## 参考文件里"有用"的部分

1. **`7c` 的 K 计数归因**（35-38 行）：这是唯一能让人不去"修"一个不存在的 bug 的信息。
   没有它，看到 5.11% 很容易去改 `hdfe.py` 的因子。
2. **`vce(robust)` = HC0 的明确表述**（48-51 行）：`iv2sls`→HC1 的映射是**命令相异**
   （regress 的 robust 是 HC1，ivregress 的是 HC0），这一点极易搞混。
3. **LIML κ 的定义与 A_κ 的隐含用法**（44-47 行）：提示了面包矩阵要用 A_κ。
4. **`small` 对 rmse 的影响**（53-54 行）：`sqrt(SSR/N)` vs `sqrt(SSR/(N-K))`。

## 参考文件里"没用上"的部分

- 它的 `kclass` / `vce_robust` / `vce_cluster` 手写实现：westata 走 linearmodels，不需要。
- 它的 78 列排版：westata 已有自己的渲染层。
- 它的 GMM 两步权重细节：westata `IVGMM` 已对到 2.2e-16。

## 真正该修的地方（不在 westata 源码里）

域报告的这 5 行是**报告口径错误**，应当改标记而不是改代码：

| 行 | 现状 | 应改为 |
|---|---|---|
| 7c | fail（Areg vs FEOLS） | 拆成两条：`Areg vs areg`（pass）与 `FEOLS vs reghdfe`（pass），另记一条"两命令差 5.11% 属口径差" |
| 10d/11d/12c | fail（HC1 vs robust） | 与已通过的 `10c/11c/12b` 合并，或改成对 `vce(robust) small` |
| 11f | fail | 复核时补 `ssc=SSC(adj=True)` 后 pass |

## 未覆盖

- 加权 IV（`ivregress [pw=]`）：westata 明确拒绝（`UnsupportedError`），域报告记为 skip，
  本轮未改。
- `eivreg`：Stata 侧 `reliab(0.5)` 直接报错，无可比对象。
- `reghdfe` 的多向吸收与 `dofadjustments()` 选项组合：本轮只验了单维 `absorb(gid)`。
