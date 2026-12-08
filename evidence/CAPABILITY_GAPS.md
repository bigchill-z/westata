# 能力缺口与「无 Stata 数值参照」条目（无任何实时捕获输出）

> 这些命令 **没有完整的 Stata 输出可给**，原因分三类：(a) westata 完全未实现或明确抛错；
> (b) 只实现子集；(c) 有实现但项目从未捕获 Stata 数值（公式来自 ado/文献）。
> 因此不存在「Stata 命令 + 完整结果」可列。本节说明每条的 Stata 命令形态、westata 行为、原因与证据出处。
>
> 所有证据出处为仓库相对路径；行号指当前工作区。

## 一、能力缺失：Stata 有、westata 明确抛错或拒绝

| Stata 命令（形态） | westata 行为 | 原因 / 证据出处 |
|---|---|---|
| `etregress ..., method(ml)`、`heckman ..., ml` | `UnsupportedError`（仅 two-step/control-function；**Stata 的 `etregress` 默认就是 ML**） | 需另一套联合 ML 估计器。`retest/FIX_REPORT.md:136–137`；`tests/conformance/registry.yml:300` |
| `frontier ..., distribution(exponential/truncated)` | `UnsupportedError` | 只实现 halfnormal 似然。`FIX_REPORT.md:138`；`registry.yml:622` |
| `sureg ..., vce(robust)` | `UnsupportedError` | 只实现 unadjusted VCE。`FIX_REPORT.md:140` |
| `teffects nnmatch ..., biasadj()` | `TypeError: fit() got unexpected keyword 'bias_adjust'` | 386 点复测中**唯一 error 项**。`FIX_REPORT.md:141`；`README.md:375` |
| `nbreg, dispersion(constant)`（NB1） | `TypeError: 不接受 dispersion` | 只实现 NB2。`FIX_REPORT.md:142` |
| `ologit/oprobit, vce(robust)` | `ValueError: only cov_type='nonrobust'` | 有序模型稳健三明治未写。`retest/REPORT.md:310` |
| `predict tobit, pr(a,b)`（例 `predict double t_pr, pr(17,.)`） | `UnsupportedError`；Stata 输出 [0.910612, 0.683815, 0.973967] | `SUPPORTED_TYPES` 不含 `pr`，`margins, predict(pr)` 工作流不可用。`retest/aggregate.json`；`REPORT.md:265` |
| `contrast h.`（Helmert） | 拒绝（仅支持 a/g/r） | `retest/aggregate.json` |
| `pwcompare, mcompare(bonferroni)` | 拒绝一切多重比较校正 | 拒把未校正 p 当已校正报。`retest/aggregate.json` |
| `xtunitroot ips/llc` 固定 N 精确临界值 | `UnsupportedError` | 需抄 IPS/Table 2。`docs/GAP_REGISTER.md:387`；`README.md:388` |
| `estat trendplots`/`grangerplot`（didregress 后） | 未实现（缺席守卫） | `docs/GAP_REGISTER.md:101` |
| `estat mvtest`（manova 后） | 未实现 | `_manovatest` 为编译内置无源码。`GAP_REGISTER.md:181` |
| `GMM C statistic`（`estat endogenous` after gmm） | 阻塞：linearmodels 要求 `initial_weight` 3×3；`_iv_gmm_cstat` 为 Mata 内置 | `GAP_REGISTER.md §8.20.47` |
| `rd_robust`（自动带宽） | 拒绝；实测目标 h=17.754（mserd），五种构造偏离 10–15% | `GAP_REGISTER.md:194,204`；`error.md:917–937` |
| `estat weakrobust` 的 CLR（Moreira 条件似然比） | 拒绝；过度识别模型默认拒绝，须显式 `ar=True` | 编译内置无 ado 源码；`registry.yml:1104`；`GAP_REGISTER.md:118` |
| `arimasoc`（ARIMA 选阶） | 未实现 | `arimasoc.ado` 可读但未移植。`README.md:388`；`GAP_REGISTER.md:236` |
| `rddensity` | 拒绝（本机 Stata 报 r(111)/r(199)） | 无 ado，B 类无参照。`GAP_REGISTER.md:263` |
| `rcm` 自动选择 | 未实现（给定 `selected=` 时精确 1e-7） | 优化器在 `.mlib`，搜索空间不可读。`GAP_REGISTER.md:314` |
| `teffects ipwra`/`ra` 的 AI-robust 方差 | `se/z/p/CI = NaN`, `variance_matches_stata=False`（psmatch ATET 已于 0.6.14 修复） | `GAP_REGISTER.md:190,196,206` |
| `synth`/`synth2` 图形（`figure`/`savegraph`/`show`/`graphlist`）、`frame()`/`symbol()` | 拒绝；`sigf`/`margin`/`bound`/`technique()` 数值不生效（`SynthResult.numerically_inactive`） | `README.md:386,404–410`；`registry.yml:1154,1167` |
| `newey, level(99)` 重显示形式 | 未实现（`fit(level=)` 可用） | `CHANGELOG.md:731` |
| `vce(opg/bootstrap/jackknife)`、`constraints()`、`offset()/exposure()`、完整权重支持（`newey`） | 未实现 | `CHANGELOG.md:732–734` |
| `logit: estat gof` 的 `group(#)` | 未实现 | `GAP_REGISTER.md:4351` |
| `estat summarize, noweights` | 未实现 | `GAP_REGISTER.md:5516` |
| `stddp`（`predict` 类型） | 已注册但未实现 | `GAP_REGISTER.md:6404,6511` |
| VECM `estat vce` | 明确拒绝（3 块参数形状） | `GAP_REGISTER.md:6450–6454` |
| `didregress, vce(hc2)` | 拒绝；解四份 Stata fixture 的有限样本因子得到负的吸收变量数，公式不描述 Stata 路径 | `README.md:375–380` |
| `arima, diffuse` / `arima, condition` | 拒绝 | `README.md:375–376` |
| `xtabond` Sargan/Hansen/AR(1)/AR(2) | 刻意省略 | `panel_dynamic.py:455–457` |
| `xtabond2`、`csdid`、`drdid`、`qreg2`、`rwolf`、`xtmixed`/`mixed` | ❌ 不做（用户包/重叠生态） | `README.md:384–389`；`GAP_REGISTER.md §3` |

## 二、有实现但从未捕获 Stata 数值（E1 无 Stata 参照）

| Stata 命令 | Stata 结果 | westata 状态 / 原因 | 证据出处 |
|---|---|---|---|
| `estat szroeter` | 无捕获；公式 `Q=n²/(2(n−1))·(h−mh)²/vh`（chi2 df=1）来自可读 `szroeter.ado:158-178` | 独立重建到 1e-12；四种拒绝条件逐字匹配 ado:13-22 | `registry.yml:1056` |
| `estat esize` | 无捕获；eta²=SS_effect/SS_total 等来自 `regress_postestimation.sthlp:599-614` 所引文献（Kerlinger 1964；Grisson & Kim 2012） | eta²≡e(r2) 精确；epsilon²/omega² 与非中心 F 区间仅验结构属性 | `registry.yml:1067` |
| `estat moran, errorlag(W)` | 无捕获；`estat_moran.sthlp:56-59` 的 Methods and formulas 缺失，无 `estat_moran.ado`（编译内置） | 实现标准随机化 Moran 检验；p 值对「无空间相关」精确但**可能与 Stata 不同**；无 spmatrix 工具链 | `registry.yml:1081`；`GAP_REGISTER.md:122` |
| `estat auc` | 无捕获的 `r(area)`；`lroc.ado:47-49` 梯形面积与 Mann-Whitney U/(n₁n₀) 代数等价 | AUC 已验不变性；翻转 y 会重拟合、AUC 不变（旧测试误判被修） | `registry.yml:1092` |
| `estat weakrobust`（仅 Anderson–Rubin 部分） | 无捕获；`ivregress_postestimation.sthlp:364-375` | AR 闭式受限 F 已实现，在 `betanull`=估计值时恒为 0；CLR 拒绝 | `registry.yml:1104` |
| `estat mundlak` | 无捕获；`xtreg_postestimation.sthlp:366-370` | 群体均值增广回归的联合 Wald 已实现；须显式传 `entity=`/`time=` | `registry.yml:1116` |
| `bsqreg` | 无具体 Stata 命令；Stata 自身 SE 在 reps(200) 种子间波动 2.7% | 容差 2e-2 为 Stata 自身波动宽度，非实现不确定度 | `registry.yml:392` |
| `permute` | 无具体捕获；shuffle order 未公开 | MT19937-64 生成器已验证，但排列调用序列不可读 | `registry.yml:805` |

## 三、明确未实现的估计命令族（Stata 有、westata 无；无结果可给）

按族紧凑列出（状态：⬜ 计划 / ❌ 明确不做）：

- **受限因变量**：`treatreg` ❌（旧名）、`etregress, ml` ⬜、`heckman, ml` ⬜（`e(se_corrected)=0`）
- **计数/离散选择**：`gnbreg` ⬜、`clogit` ⬜、`mlogit` ⬜、`mprobit`/`hetprobit`/`cloglog` ⬜、`nlogit`/`asmprobit`/`cmxtmixlogit` ❌
- **分位数**：`iqreg` ⬜、`qreg2` ❌；`sqreg`/`bsqreg` VCE 仅分布一致（见主报告）
- **面板**：`xtdpd`/`xtdpdsys` ⬜（系统 GMM 附加矩未实现）、`xtheckman` ⬜、`xtcloglog`/`xtmelogit` ⬜、`xtcointreg` ⬜、`xtfrontier` ⬜、`xtmixed`/`mixed` ❌、非平衡面板的 `xttest0` ❌（2.5% 差无法闭合）
- **多方程/系统**：`sureg, isure` ⬜、`nlsur` ⬜、`gmm (expr)` ⬜、`frontier, distribution(truncated/exp)` ⬜、`sem`/`gsem` ❌
- **因果推断**：`didregress` 多期交错 ⬜、`stteffects` ⬜、`csdid`/`drdid` ❌
- **复杂抽样**：`svy: logistic/probit` ⬜、`svy: tabulate/ratio` ⬜、`svy bootstrap/brr/jackknife` ⬜、`subpop()` ⬜、`poststratify` ⬜、完整 svy（90 文件）❌
- **时间序列**：`svar` ⬜（且 Stata 自身禁止 SVAR 后 `fcast compute` r(498)）、`vecnorm`/`vec_stable` ⬜、`vec_rank` 固定 N 精确临界值 ⬜、`arch` EGARCH/GJR ⚠️（能跑未单独验证）、`vec` 漂移项 ⚠️（westata `[-0.0227,-0.0324]` vs Stata `[-0.0257,-0.0025]`）
- **重抽样**：`simulate` ❌、`permute, enumerate` ❌、分层/整群 bootstrap ⬜
- **明确排除的子系统**：Mata（独立运行时）、SEM/GSEM（62+32 文件）、生存分析 `st*`（724）、bayes:（96）、`mi`（210）、DSGE（19）、`sspace`/`ucm`/`mgarch`、绘图、数据管理、Stata 宏语言
- **数据管理/I/O**：`gen`/`replace`/`egen`/`merge`/`reshape`/`collapse`/`use`/`save`/`import` 等全部 ❌（由 pandas 替代），仅有 `ws.read_stata()` 薄封装
- **图形**：`graph twoway`/`bar`/`marginsplot`/`coefplot`/`graph combine` 等全部 ❌（matplotlib 替代）

## 四、语义/元数据差异（数字对或无法比，但含义不同）

| Stata 命令 | Stata 结果 | westata 结果 | 为什么不改 / 出处 |
|---|---|---|---|
| `ivregress 2sls/liml/gmm ...`（无 `small`） | `e(df_r)=.`（缺失哨兵 8.99e307） | `e(df_r)=N` | 该槽位同时是推断自由度；填缺失会让 p 值/CI 静默 NaN。`FIX_REPORT.md:120–122` |
| `regress ..., vce(cluster gid)` | 打印 `F(2,29)` 但存 `e(df_m)=1`, `e(rank)=2` | `e(df_m)=2`, `e(rank)=3`（另给 `e(df_b)`） | Stata e() 自相矛盾；照抄会打印 `F(1,29)` 而数字为 F(2,29)；`e(F)` 差 6.5e-16。`FIX_REPORT.md:123–125` |
| `hausman FEm REm`（方差差非正定） | `chi2=-2.3542427182283783`, df=2, p=1（警告） | `chi2=0`, df=2, p=1 | 二次型刻意 clamp 到 0。`FIX_REPORT.md:126` |
| `xtreg, fe` 的 `e(df_m)` | 31（含 29 个吸收效应） | 2 | 同名不同义；westata 的 `e(F)` 仍与 Stata 相同。`retest/domains/panel/results.jsonl:2` |
| 面板 ML 的 `e(ic)` | Stata `ic = k+1`（AIC 惩罚项，如 `logit_sim.json:27` ic=4） | `panel_nonlinear.py:725` 存为迭代次数（xtlogit re=156、xttobit=162） | 静默错误；移植 `-2ll+2e(ic)` 得无意义数。`retest/gaps/discrete_limited_gaps.md:554` |
| `ologit/oprobit` 切点命名 | `cut1`/`cut2`（裸，`ologit.json:80-85`） | `/cut1`/`/cut2` | 参数名不同，`r.params["cut1"]` KeyError。`discrete.py:1541` |
| `nbreg` 的 `alpha`/`ll_c`/`chi2_c`/`rank0` | `alpha=0.4202819121555145`, `ll_c=-1025.0164795366088`, `chi2_c=96.45036022672957`, `rank0=2`（`nbreg.json:45`） | 缺失；旧 `e(ll_0)=NaN` 使 summary 误走 Regress 分支 | 后续章节部分补齐。`GAP_REGISTER.md §8.20.28` |
| `var` 的 `.e` | 38 键（`var.json:60-97`：T/tmax/tmin/N_gaps/ll_1/2/r2_1/2/rmse_1/2/chi2_1/2/p_1/2/hqic/fpe/mlag/detsig） | `VARResults` dataclass 无 `.e`，`result.e[...]` AttributeError | `tseries.py:343` |
| `fcast_graph` | Stata 用真实时间轴 `t` 作图 | westata 用 step 1..N；x 轴刻度与 observed 覆盖区间不同 | 纯绘图语义，不影响数值。`GAP_REGISTER.md:184` |
