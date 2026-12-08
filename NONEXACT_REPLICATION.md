# westata 尚不能「完美精确复刻」Stata 的全部命令清单

> **📌 详细版见 `evidence/` 目录。按你的最新要求，所有命令只使用
> `D:\DeskBox\文件夹\计量经济学\python实现\data` 里的数据；每个 Stata 脚本第一行都是
> `use "<该目录>/<文件>.dta", clear`，不再用 `set seed`/`gen` 自造数据。**
>
> | 章节 | 文件 |
> |---|---|
> | **真实数据：完整 Stata 脚本（use 数据）+ 完整打印输出（26 节）** | [evidence/realdata/stata_output.txt](evidence/realdata/stata_output.txt) · [可重放 .do](evidence/realdata/stata_output.do) · [捕获脚本](scripts/capture_full_output_v2.py) |
> | **真实数据：westata vs Stata 逐参数对比（离散/面板）** | [evidence/realdata/COMPARE_discrete_panel.txt](evidence/realdata/COMPARE_discrete_panel.txt) |
> | **真实数据：westata vs Stata 逐参数对比（时间序列/有限因变量/分位数）** | [evidence/realdata/COMPARE_tseries_limited.txt](evidence/realdata/COMPARE_tseries_limited.txt) |
> | **真实数据：westata vs Stata 逐参数对比（因果/后估计）** | [evidence/realdata/COMPARE_causal_postest.md](evidence/realdata/COMPARE_causal_postest.md) |
> | 能力缺口与无 Stata 数值参照项（抛错/拒绝/未实现/元数据） | [evidence/CAPABILITY_GAPS.md](evidence/CAPABILITY_GAPS.md) |
> | 早期自造数据的捕获（已被上列真实数据版取代，仅留作历史） | `evidence/stata_complete_output.txt`、`evidence/REPORT_*.md` |
>
> 上述 Stata 输出由本机 StataNow 19.5 (MP) 通过 `pystata` **实跑捕获**，输出为完整实测表
> （含所有系数、SE、t/z、p、置信区间、N 与拟合统计量），非摘录；对比数字来自同一份 `.dta`
> 在 Stata 与 westata 两侧同时运行。
>
> **真实数据上的实测发现摘要**（与旧文档快照不同，以此为准）：`xtreg, re` 在 munnell.dta 上
> 5 个系数与 SE 全不同（b 差 0.11–1.90%）；`hausman` chi2 差 2.26%（RE 的下游结果）；
> `teffects psmatch` SE 差 0.20%、`nnmatch` SE 为 NaN、`ra` SE 差 4.7e-6；
> `synth` smoking 的 RMSPE 差 5.54e-5；GARCH 在 szzs.dta 上 westata 优化器停滞；
> frontier exponential 抛 ConvergenceError。多数其余命令（regress/IV/test/lincom/nlcom/margins/
> tobit/truncreg/intreg/rreg/qreg/heckman/etregress/var 等）在真实数据上吻合到机器或近机器精度。
>
> 生成日期：2026-12-05。被测版本：`pyproject.toml` = **0.6.14**（含未提交改动）。
> 基准：**StataNow 19.5 (MP)**，所有数字来自 `e(b)/e(V)/e()/r()` 全精度捕获或实时跑出的输出。
>
> **口径说明**：本清单的「精确」= 机器精度（相对差 ≤ 1e-9，档位 A）。凡相对差 > 1e-9（档位 B–E）、
> 只实现子集、语义不一致、或抛错拒绝的命令，都属本清单范围。证据等级 E3 = 可重放且机器精度；
> E2 = 有界可测差异；E1 = 实质差异或无 Stata 参照。
>
> **证据来源**（仓库相对路径）：`tests/conformance/registry.yml`（102 条：59 E3 / 28 E2 / 15 E1）、
> `retest/REPORT.md`、`retest/FIX_REPORT.md`、`retest/aggregate.json`（386 点独立复测）、
> `docs/GAP_REGISTER.md`、`docs/USING_WITH_STATA.md`、`README.md`、`CHANGELOG.md`、`options.md`、
> `docs/STATA_ALIGNMENT_SUMMARY.md`，以及 `tests/conformance/stata_fixtures/*` 的全精度捕获。

---

## 第一部分：数值上「能跑但不精确」的命令（有 Stata 命令与实测结果）

### A. 官方 README「已知偏差」表（11 条，最权威的当前快照：README.md:355–373）

| # | Stata 命令 | Stata 结果（实测） | westata 结果 / 差距 | 原因与出处 |
|---|---|---|---|---|
| 1 | `xtgls y x1 x2, panels(correlated)`（30 面板×6 期，Sigma 30×30 秩≤6） | `b=[0.7355450088927706, -0.6698748431243466, 0.8966002302839814]`；Stata 警告 "results are based on a generalized inverse of a singular matrix" | `b=[0.8903651583094383, 0.6004936139921873, -0.528179102002831]`，**相对差 2.1e-1**、SE 差 3.4 倍（README 记最差 **3.4e+00**） | Sigma 奇异、广义逆不唯一；该设定 m>T 本不适用。`aggregate.json`，`README.md:363` |
| 2 | `teffects nnmatch (y x1 x2) (t)`（nneighbor 1/3、atet） | ATE `b=1.971774290578732`，**AI-robust SE=0.1199330970504258**；N=400,n1=205,n0=195；ATET 点估计亦精确 | b `1.971774290578733`（rel **4.5e-16**，精确）；SE `0.11383146295432885`（rel **5.1e-2**）；nneighbor(3) SE rel 4.5e-2；ATET SE rel 7.1e-2 | `[CAUSAL] teffects nnmatch` 的 Abadie–Imbens 方差用编译 Mata `_matchnn_estimates`，算术不可读；`registry.yml:662`、`README.md:364` |
| 3 | `frontier y x1 x2, distribution(exponential)` | `sigma_u=0.15239229612035382`, `sigma_v=1.064914648636322`, `ll=-745.970270319937` | `/lnsig2u -3.76259437 → -3.76829493`（rel 1.52e-3）、SE `7.4443→7.7657`（rel **4.32e-2**） | sigma_u 近不可识别；在 Stata 参数点似然完全吻合。`aggregate.json`，`README.md:365` |
| 4 | `bsqreg y x1 x2, quantile(.5) reps(500)` | bootstrap SE（Stata 自身种子间波动大） | b rel **3.38e-16**（精确）；SE rel **2.995e-2** | bootstrap VCE 蒙特卡洛未收敛；有限重复数下无法逐值吻合。`README.md:366` |
| 5 | `permute ..., reps(400)`（弱效应，6 seed） | Monte Carlo p 值；未置换统计量吻合到 2.80e-15 | 6 个 seed 的 p 值差 **1.21e-2** | Stata 的 shuffle order 未公开；MT19937-64 生成器已复现，但排列调用序列不可读。`README.md:367` |
| 6 | `arima y, arima(1,0,0)`（及 `arima(0,1,1)`/`arima(1,1,1)`/sarima） | `_cons=-0.007034906041697678, L.ar=0.5680137946853618, /sigma=0.9737452551750237`；`ll=-417.8886341590564`, `aic=841.7772683181128` | `const=-0.007015663294222964`（rel **2.74e-3**）、`ar.L1=0.5680040716576237`（rel 1.71e-5）、`sigma=0.9737244892500376`；SE rel 6.68e-5；ll/aic 差 ~1e-10（README 记最差 **5.5e-3**） | 同一似然面（在 Stata 参数点评估 westata ll 差 1.58e-7），statsmodels 收敛更彻底、似然**更高**；Stata 报 OPG SE、statsmodels 解析 Hessian。`registry.yml:155`, `README.md:368` |
| 7 | `rreg y x1 x2` | x1 `2.014204`, x2 `-.5340517`, _cons `.9933214`；SE `.0564219/.0525755/.0545107`；`e(F)=688.92` | b `2.0144573/-.5341/.9933`；SE `.0548424/.0543542/.0545657`（−2.8%/+3.4%/+0.1%）；`e(F)=683.6`（0.8%）；最差 **1.0e-3** | `[R] rreg` 引 Street-Carroll-Ruppert (1988) 未给出 leave-one-out 构造；已记录不调参。`registry.yml:380`, `README.md:369` |
| 8 | `xtlogit y x1 x2, pa` | x1 `0.3007615470018262`, x2 `-0.2542735657384027`, _cons `0.1488733810746218` | 系数差 `9.1e-6/9.7e-6/7.4e-8`；最差 **1.1e-3** | GEE 非似然、工作相关处理；无 replay fixture。`registry.yml:417`, `README.md:370` |
| 9 | `heckman y x, select(selected = z), twostep` | x `.0367055`, _cons `.0706062`, select:z `.0433423`（SE）；lambda `.2861034` | 修正后 SE `.036413/.072621/.042623`（±3%）；最差 **1.9e-5**（修正 VCE 后） | two-step 估计量 vs Stata ML 的 SE；`method='ml'` 曾不支持，0.6.14 已加入 ML 路径。`registry.yml:279`, `README.md:371` |
| 10 | `estat granger`（`didregress` 后） | `F(6,59)=0.38`, `p=.8886` | `F=0.59`（差 **0.21**，最差 **5.5e-1**）；自由度 `(6,59)` 精确 | `_abs_hat_correct` 藏在 `lmataado.mlib` 内。`GAP_REGISTER.md:104`, `README.md:372` |
| 11 | `teffects psmatch (y) (treat x1 x2), atet` | `nsw_dw`：ATET `2639.8646`、方差 `714.7758`；seed 200：ATET `295.4304350973`、方差 `9434.6840`（nocorrection `14100.9937`） | 0.6.14 已把 `k²−k` 改为 `k²−k'` 且 `J^X_L` 用原始欧氏距离，**两分支逐位精确**：`518447.22/510904.48`、`14100.9937/9434.6840`；`variance_matches_stata=True` | 曾用 `K_j²−K_j`（并列时错）；**本项在 0.6.14 已解决，README 的 2.8e-2 是旧快照**。`options.md:189–243` |

### B. registry.yml 中其余 E2 命令（有界差异，不能声称机器精度）

> 全部来自 `tests/conformance/registry.yml`；`retest_gap` 为独立 386 点复测的降档记录。
> 「Stata 命令」取自各条 `sources.ref`（多为 faithful 捕获的合成数据命令）。

| 命令 | Stata 命令（数据集） | Stata 结果（全精度） | westata 差距 / 最差档 | 原因 |
|---|---|---|---|---|
| `probit` | `probit y x1 x2`（600 obs 合成） | retest 例 `probit (default)` rel B: param 1.79e-9, SE 3.25e-10 | 原测 1.5e-7；**tier B** | 优化器路径：Newton vs statsmodels 在平坦似然上停点不同。registry:95 |
| `poisson` | `poisson y x1` | `b=[0.5621323747776179,0.27912014023566867]`, `ll=-728.4494802267582`, `chi2=221.27672418628435`, N=500 | 原测 3.9e-13；retest param 2.91e-8 / SE 5.26e-9，**tier B** | statsmodels 收敛；独立扫描发现 B 档。registry:107 |
| `tobit` | `tobit y x1 x2, ll(2)`（800 obs；另 `ul(2.5)`、`ll(0) ul(2)`） | `tobit yu x1 x2, ul(2.5)` b rel 4.93e-9 | slopes 8.5e-8、SE 6.4e-7；**tier B**，3 行 | /sigma 与 var(e.y) 参数化；sigma 的 SE 曾错 5.4–66%（已修到 5.1e-8）。registry:141 |
| `nlcom` | `nlcom exp(_b[x1]) after regress`；`nlcom _b[weight]/_b[foreign]` | exp `_b[x1]`=`7.298097`, SE `.3291511`, CI `[6.652973, 7.943221]`；比值 `-1.911292`, SE `.0912806` | 数值相同；retest **tier C** 4 行（p 值/区间比较口径） | Stata 用 z/正态区间（即使在 regress 后），westata 已跟随；旧版用 t 分布是错的。registry:172 |
| `truncreg` | `truncreg y x1 x2, ll(0)`（582 obs） | x1 `1.568894`, x2 `-.5033393`, _cons `.9280214`, `/sigma .8153158`；retest param 1.05e-7 / SE 6.74e-6 | **tier C** 3 行 | 自实现截断似然；`chi2` 差 9.22e-6~1.61e-4。registry:255 |
| `intreg` | `intreg lo hi x1` | x1 `1.197311`, _cons `1.94128`, `/lnsigma -.0827015`；retest param 2.88e-9 / SE 2.01e-6 | **tier C** | 报告 `/lnsigma`；点区间退化为 OLS。registry:267 |
| `zip` | `zip y x1, inflate(x1)`（1200 obs；另 `zip y_zi x1 x2, inflate(x1 x2)`） | x1 `.559456`, _cons `.4039659`, inflate x1 `.0033665`, inflate _cons `-1.016455` | b rel 2.46e-8、SE rel 5.78e-8、`e(V)` rel 9.05e-7；**tier B** | 收敛 + 方程系数命名对齐。registry:303 |
| `zinb` | `zinb y x1, inflate(_cons)`（1200 obs） | `LR chi2(1)=293.89`, `ll=-2028.728`；inflate _cons `-14.07` | b rel 5.92e-6、`e(V)` rel 2.65e-6；inflate 截距 westata `-13.24`（SE 数百）；**tier C** | 离散度报 `/lnalpha`；该 DGP 膨胀截距弱识别。registry:315 |
| `ztp` | `ztp y x1`（660 positive counts） | x1 `.5415945`, _cons `.4189287`；`predict, n` = exp(xb)（逐观测 max\|d\|=0） | b rel 3.60e-8；**tier B**；`predict, n` 曾返回截断均值 mu/Pr(y>0)（语义错） | 零截断似然；dispatch bug。registry:327 |
| `tnbreg` | `tnbreg y x1, ll(0)`（802 obs） | x1 `.6035713`；`e(alpha)` rel 7.54e-7 | b rel 8.98e-7；**tier B** | bfgs 默认 `gtol=1e-5`。registry:339 |
| `xtlogit, fe` | `xtlogit y x1 x2, fe`（120×8 面板） | x1 `.3307537` (se `.0807304`), x2 `-.3134259`；N=156,N_g=26,N_drop=24 | westata `.3307538/-.3134260`，b rel 3.70e-8、SE rel 3.40e-6；**tier C** | 条件 logit 枚举 C(T,k)；SE 来自数值 Hessian vs Stata OIM。registry:405 |
| `xtprobit, re` | `xtprobit y x1 x2, re` | x1 `0.20983396078276506`, x2 `-0.17655902464995493` | b 差 2.4e-8 / 1.0e-7，SE rel 1.16e-4；**tier C** | Gauss–Hermite 积分点（12 vs Stata mvaghermite）。registry:429 |
| `xttobit` | `xttobit y x1, ll(.5)` | x1 `0.9020131009529725`, _cons `0.9253712092561762` | b 差 1.3e-9，SE rel 7.49e-6；**tier C** | 随机效应 quadrature；50 点不比 12 点更接近。registry:440 |
| `xtpoisson, fe` | `xtpoisson y x1, fe` | `_b[x1]=.50418026583838182`, `_se[x1]=.034435190766923057` | b gap 4.7e-9、SE gap 2.9e-7；**tier C** | 四种数学等价似然写法在第九位有效数字分歧（浮点路由）；采用 multinomial-logit 形式。registry:451 |
| `xtpoisson, re` | `xtpoisson y x1, re` | x1 `0.47955085149744847`, _cons `0.3485992628857865`, lnalpha `-2.073955137815788` | b gap 3.9e-8；SE rel 1.78e-4；**tier C** | gamma 比值似然 + Hessian。registry:462 |
| `nl` | `nl (y = {b0}*exp(-{b1}*x))`（300 obs） | `/b0 4.943526` (se `.0381662`), `/b1 .7912568` (se `.0080793`)；TSS 1017.4143（未中心化） | b rel 1.57e-7、SE rel 1.73e-7；**tier B**；默认起点全 1 时 LM 停滞（RSS 4.54e8） | Gauss-Newton vs Stata LM+网格起点；AST 白名单编译。registry:602 |
| `jackknife` | `jackknife: mean y`；`jackknife: regress y x1 x2` | mean b `0.7552785610919946`, V `0.015102300026884398`；精确有理真值 V=`0.0151023...` westata 差 6.4e-15、**Stata 差 5.11e-7** | b gap 0、V gap 3.7e-9（mean）；regress V gap 7.4e-6；**tier C** | Stata 以 **float32** 存每个 replicate；westata 更准。registry:778 |
| `bootstrap` | `bootstrap r(mean), reps(200) seed(20261023): summarize y` | `_bs_1 b=.7552786`, se `.1314638`, CI `[.4976142,1.012943]`；100 reps seed 20241024 时 `regress` SE rel 8.7e-9 | b gap 0、SE gap 1.1e-9（rel 1.4e-8）；**tier B** | `bsampl_w` 返回权重且用第二条 uniform 流打破并列；MT19937-64 已复现。registry:792 |
| `bootstrap/permute exp_list` | `bootstrap (m: value=r(mean)), reps(2000) seed(20261023)` | `_bs_1 1.838715`, se `.073721` | westata `1.838714755904454`, se `0.0735211625879815`（0.27% @2000 reps）；**tier B** | `[U] exp_list` 是小封闭文法，已实现；两条拒绝（裸 `_b`、`[eqno]_b[x]`）。registry:818 |
| `nbreg` | `nbreg y x1` | `b=[0.5101678164950636,0.30657559564054865,-0.8668295734538328]`, `ll=-976.791299423244`, `alpha=0.4202819121555145` | param 1.7e-5、SE 9.1e-7、`e(ll)` 8e-12；retest b rel 2.69e-7、SE 1.82e-8；**tier B** | 需把 statsmodels alpha 经 delta 法转成 Stata lnalpha；bfgs gtol。registry:930 |
| `oprobit` | `oprobit y x1 x2`（4 类） | `b=[0.7731234804961883,-0.3759986809984702,-0.6307099807766061,0.43029416282896393]`, `ll=-639.428821703227` | b rel 4.15e-9；**全 `e(V)` rel 1.79e-8**（FIX_REPORT 记为 1.5e-8，唯一未修到 A 者） | 在 Stata 的 `e(b)` 上 westata 协方差复现 `e(V)` 到 2.5e-14；残差来自 Stata 停在 `\|g\|=9.1e-6`。registry:952 |
| `var` | `tsset t; var y1 y2, lags(1)` | `b=[0.43522062,0.11999623,-0.05266856; 0.16630279,0.35113159,0.03693940]`；`ll=-1144.5503147111253`, `fpe=1.095724656606479` | 系数 2.9e-15；retest `varsoc` FPE rel 2.30e-6；**tier C，9 行** | 降档来自信息准则表（FPE），非系数；方程分组。registry:964 |
| `arch` | `arch yg, arch(1) garch(1)`（600 obs） | `mu=-0.03855928611822129`, `alpha=0.1021076361382543`, `beta=0.8383573272237073`, `omega=0.05818581850545037`；`ll=-824.3779300105509`, `e(archi)=0.9690947048974677` | westata `mu=-0.03856557`, `alpha=0.10212581`（rel **1.78e-4**）, `beta=0.83835569`, `omega=0.05817553`；SE 差最大 **2.8e-1**（beta se .0462 vs .0800） | 两个独立成因：① Stata `e(vcetype)=OPG`，westata 原用 arch 包 robust（已修 `cov_type="opg"`）；② 预样本 h0 不同（Stata 用 e(archi) vs arch backcast）→ 两个目标函数；且 Stata 依 `nrtolerance(1e-5)` 提前停（其 ll 比自身峰值低 ~1e-4）。**z/p 不可引用**。registry:976 |
| `predict` | `predict xb/residuals after regress`；`predict pr/xb after logit`；`predict e(2,.)/ystar(2,.) after tobit`；`predict n after poisson` | `predict poisson: n` rel 2.44e-9 | xb 1.6e-15、residuals 5.1e-13（OLS）；pr 3.1e-11、xb 3.6e-10（logit）；tobit e(a,b)/ystar 5.8e-10；**tier B，17 行** | 两个真 bug 已修（e/ystar 互换、z>7 时 1-Phi 溢出）。registry:997 |
| `vecrank (Johansen)` | `vecrank y1 y2, lags(1/2/3)` | lags(1) trace `[288.3450, 3.7832]`，eigenvalues `[0.50992,0.00944]`；lags(2) `[195.9673,4.1665]`；lags(3) `[156.0040,3.7308]` | 原 statsmodels `287.2485/1.7922` vs Stata；改为矩矩阵直接计算后全精确；retest **tier C** 6 行 | k_ar_diff=0 时 statsmodels  disagree；特征值需从最小向上累积；临界值表来自 Osterwald-Lenum（与 Stata Johansen 1995 在边界不同：3.76 vs 3.8415）。registry:1019 |
| `pperron / kpss` | `pperron y1`（400 obs 随机游走） | Stata 打印 `Newey-West lags = 5`, `Z(t) = -1.953` | westata `-1.953113`（lags=5），差 1.6e-2 → 按 Stata 规则 `floor(4*(n/100)^(2/9))` 后与三位显示一致；retest **tier B** 8 行 | 旧差来自让 arch 自选带宽。`kpss` 已被 StataNow 19 移除（r(199)），无法对照。registry:1043 |
| `synth` | `synth cigsale lnincome age15to24 beer retprice, trunit(3) trperiod(1989)`（smoking.dta）；及 `basque.dta`、`var(period)`、`nested allopt` 等扩展 | 6 份全精度 `e()` 矩阵捕获（V_matrix/W_weights/X_balance/Y_synthetic/RMSPE） | `\|dV\|≤1.4e-13`（机器精度）；`\|dW\|=0`（6/8），最差 9e-3；`\|dX_balance\|` 最差 9.3e-2；`\|dY_synthetic\|` 最差 2.9e-1；`\|dRMSPE\|` 良态 ≤3.6e-4、最差 6.9e-2。`nested allopt` 复现 W 精确、RMSPE 3.5e-9；plain nested loss 6.2580 vs Stata 6.5268 | QP 最优面非唯一；Vmax>0.98 时 H 秩亏，Stata Vanderbei/LOQO 内点法早停；westata 用自适应内点法（对偶间隙由 margin=0.005 派生）。E3 作为整命令声明被排除。registry:1154 |
| `synth2` | `synth2 cigsale ... cigsale(1988) cigsale(1980) cigsale(1975), trunit(3) trperiod(1989) xperiod(1980(1)1988) nofigure`（及 placebo(unit)/placebo(period(1985))/loo） | 5 份全精度捕获 | `e(N/T/.../J)`、`e(U_wt)` 精确；`\|dbal\|≤6.6e-14`、`\|dV_wt\|≤1.2e-14`；`\|drmse\|≤2.7e-5`、`\|dr2\|≤1.4e-8`、`\|datt\|≤2.7e-7`；`\|dpval\|≤3.8e-6`（cut(2) 时 ≤1.8e-2）；`e(mspe)` 最差 2.1e1（2/39 退化伪单位） | 包装器，全部优化委托 `ws.synth`，继承其 E2 RMSPE；退化单位 QP 秩亏。图形选项 frame()/symbol() 拒绝。registry:1167 |

### C. registry 中「无 Stata 捕获、公式来自源码/文献」的 E1 条目（无法逐值对拍）

| 命令 | Stata 命令 / 依据 | Stata 结果 | westata 状态与原因 |
|---|---|---|---|
| `estat szroeter` | `estat szroeter`；公式抄自可读 `szroeter.ado:158-178` | 无捕获值；`Q=n²/(2(n-1))·(h-mh)²/vh`，chi2(df=1) | 独立重建到 1e-12；四种拒绝条件逐字匹配 ado:13-22。`registry.yml:1056` |
| `estat esize` | `estat esize`；`regress_postestimation.sthlp:599-614` | 无捕获值；eta²=SS_effect/SS_total 等 | eta² ≡ e(r2) 精确；epsilon²/omega² 来自文献（Kerlinger 1964 等），非中心 F 区间仅验结构属性。`registry.yml:1067` |
| `estat moran` | `estat moran, errorlag(W)`；无 `estat_moran.ado`，帮助文件的 Methods and formulas 缺失 | 无捕获值 | 实现标准随机化 Moran 检验；p 值对「无空间相关」精确但**可能与 Stata 不同**；无 spmatrix 工具链。`registry.yml:1081` |
| `estat auc` | `estat auc`（`lroc.ado:47-49`） | 无捕获的 `r(area)` | AUC 与 Mann-Whitney U/(n1n0) 代数等价；翻转 y 会重拟合、AUC 不变（旧测试误判被修）。`registry.yml:1092` |
| `estat weakrobust` | `estat weakrobust`；`ivregress_postestimation.sthlp:364-375` | 无捕获值 | **仅部分实现**：Anderson–Rubin 闭式 F 已实现；**CLR 明确拒绝**（Moreira 条件似然比需模拟，Stata 为编译内置）；过度识别模型默认拒绝，须显式 `ar=True`。`registry.yml:1104` |
| `estat mundlak` | `estat mundlak`（`xtreg_postestimation.sthlp:366-370`） | 无捕获值 | 群体均值增广回归的联合 Wald 已实现；须显式传 `entity=`/`time=`（结果对象只存编码组标签）。`registry.yml:1116` |
| `bsqreg`（另见 A.4） | — | 无具体命令；Stata 自身 SE 在 reps(200) 种子间波动 **2.7%** | 容差 2e-2 是 Stata 自身波动宽度，不是实现不确定度。`registry.yml:392` |
| `permute`（另见 A.5） | — | 无具体命令 | 生成器 MT19937-64 已验证，但 shuffle order 不可复现。`registry.yml:805` |

### D. 已量化但刻意不追查的「最后一位」差异（docs/GAP_REGISTER.md:55–69, docs/USING_WITH_STATA.md:56–74）

| Stata 命令 | Stata 结果 | westata 结果 | 差异 / 原因 |
|---|---|---|---|
| `logit ..., or` | 优势比末位 | — | 第 7 位有效数字；指数运算放大似然面停点差，两次测量方向相反 |
| `ologit` cut 点 | — | — | 5.6e-8；似然一致到 15 位，优化器散布 7e-5 远大于此 |
| `xtlogit`/`xtpoisson` 系数 | — | — | 第 7 位；ML 优化器精度 |
| `e(F)`（部分拟合） | — | — | 3.4e-12；已改均方比，普通拟合精确 |
| `arima` | `ar=.30378675`, `ll=-698.73643`（另一数据集） | `ar=0.306550`, `ll=-698.92606` | 估计量差异（状态空间 MLE 参数化），20+ 次试探无方向，不调参 |
| `arch`（推断不可引用） | z(garch)=**9.755**, p(omega)=**4.97e-02**, ll=-1025.4176185349 | z(garch)=**16.942**, p(omega)=**1.55e-03**, ll=-1025.4148259782（更高） | Stata 提前停、westata 收敛到更高似然；两者都拒绝 5% 但一个「临界显著」一个「高度显著」 |
| `VECM` 协整方程 `chi2` | `mpyr.dta` 联合 `794.1155`；synthetic `3532.717` | 对角和 `927.74` / `3425.16` | Stata 用 `test [_ce1]:<vars>` joint Wald，需 `V_beta` 非对角；Stata 不通过 e() 暴露 V_beta，四种重建被否，拒绝凑数（P>chi2 同为 0.0000） |
| `didregress, estat ptrends` | `0.251088` | `0.2542` | 五种约定已排除，量化未追查（`VERIFICATION.md:100`） |

---

## 第二部分：语义/接口不一致（数字对或无法比，但输出含义不同）

### E. 故意保留的偏差（FIX_REPORT.md §4）

| Stata 命令 | Stata 结果 | westata 结果 | 为什么不改 |
|---|---|---|---|
| `ivregress 2sls/liml/gmm ...`（无 `small`） | `e(df_r)=.`（缺失哨兵 `8.99e307`） | `e(df_r)=N` | 该槽位同时是推断自由度；填缺失会让 p 值/CI 静默变 NaN，需重构 `results/base.py` |
| `regress ..., vce(cluster gid)` | 打印 `F(2,29)` 但存 `e(df_m)=1`, `e(rank)=2` | `e(df_m)=2`, `e(rank)=3`（另给 `e(df_b)`） | Stata e() 自相矛盾；照抄会打印 `F(1,29)` 而数字是 F(2,29)。`e(F)` 本身差 6.5e-16 |
| `hausman FEm REm`（方差差非正定） | `chi2=-2.3542427182283783`, df=2, p=1（附警告） | `chi2=0`, df=2, p=1 | 二次型刻意 clamp 到 0；p/df 相同。`registry.yml` 记为「行为变化」 |
| `xtpcse ..., time()` 省略 | 无 `tis` 时报错 | 平衡面板按行序推断期；非平衡无 time= 报 r(459) 并建议 `pairwise` | 与 Stata 无 `tis` 时行为一致 |
| `testnl _b[weight]=1, _b[foreign]=0`（逗号/空格联合） | StataNow 19.5 报 **r(198)** | westata 接受并给出 chi2=3844373.727, df=2, p=0 | westata 接受超集（反向不兼容），非算术错 |
| `lrtest` df=0 / 非嵌套 | r(498) / 负 LR `−2.6835, p=1` | 0.6.14 已对齐（r(498)/−2.6835） | 旧行为已修 |

### F. 元数据/e() 表面缺口（agent-4 汇总，多数已在 GAP_REGISTER §8.20 修复，差异多为旧快照）

| Stata 命令 | 具体缺口（旧快照 → 当前） | 证据 |
|---|---|---|
| `xtreg y x1 x2, fe/re/be/fd` | 曾只存 12 键、缺 `r2_w/r2_b/r2_o/sigma_u/sigma_e/rho/theta/N_g/g_*/F_f/p_f`；Stata `r2_w=0.746909132904255, r2_b=0.11533850253623153, sigma_u=0.9742361556538821, rho=0.7898870904613731, df_m=31`，westata 曾全 None / df_m=2。**§8.20.16 记为已补齐到 37/37、20/20、23/23 覆盖**，但 2026-10-24 `aggregate.json` 仍报缺 → 状态取决于会话进度 | `GAP_REGISTER.md:1703–1714`, `retest/gaps` |
| `ologit/oprobit` | 切点参数名 `/cut1` vs Stata 裸 `cut1`（`ologit.json` names=x1,x2,cut1,cut2）；`e(ic)` 在面板族被错存为迭代次数（xtlogit re=156、xttobit=162） | `registry.yml`, `discrete.py:1541`, `panel_nonlinear.py:725` |
| `nbreg` | `alpha=0.4202819121555145`、`ll_c=-1025.0164795366088`、`chi2_c=96.45036022672957`、`rank0=2` 缺失；旧 westata `e(ll_0)=NaN` 导致 summary 误走 Regress 分支 | `nbreg.json:45`, `GAP_REGISTER.md §8.20.28` |
| `manova` 四统计量 | 已实现 Wilks + Rao F；Pillai `0.5710 F=47.35(df 4,474)`、Lawley `1.3307 F=78.18(df 4,470)`、Roy `1.3306 F=157.67(df 2,237)` 等已解出但旧快照未落地；当前 §1 记四统计量均已实现 | `GAP_REGISTER.md:181`, `__canon.ado:676-749` |
| `var`/`vec`/`vec_rank`/`manova`/`teffects` | 返回 dataclass 无 `.e`（`result.e[...]` AttributeError）；`var` 缺 `tss/tmax/tmin/N_gaps/ll_1/2/r2_1/2/rmse_1/2/chi2_1/2/p_1/2/hqic/fpe/mlag/detsig`（`var.json:60-97` 有值） | `tseries.py:343,971`, `systems.py:1011-1057` |
| `fcast_graph` | Stata 用真实时间轴 t 画图，westata 用 step 1..N；x 轴刻度与 observed 覆盖区间不同（纯绘图语义） | `GAP_REGISTER.md:184` |

---

## 第三部分：能力缺口与明确拒绝（抛错或不支持）

### G. 明确不支持、抛 `UnsupportedError` / 拒绝的 Stata 命令

| Stata 命令 | westata 行为 | 原因 / 出处 |
|---|---|---|
| `etregress, method(ml)`；`heckman, ml` | `UnsupportedError`（仅 two-step/control-function；注意 **Stata 的 etregress 默认就是 ML**） | `FIX_REPORT.md:136–137`；0.6.14 的 `psmatch` ML 路径为新增，etregress ML 仍Unsupported（见 registry:291） |
| `frontier, distribution(exponential/truncated)` | `UnsupportedError`（只 halfnormal） | `FIX_REPORT.md:138` |
| `xtgls, corr(ar1)` | 旧快照 `UnsupportedError`；**§8.19 记为已实现到机器精度（b 6.6e-16、SE 1.3e-16）**；`corr(psar1)` 仍拒绝 | `GAP_REGISTER.md §8.19` |
| `sureg, vce(robust)` | `UnsupportedError` | `FIX_REPORT.md:140` |
| `teffects nnmatch ..., biasadj()` | TypeError：`fit()` 无此参数（aggregate.json 唯一 error 项） | `FIX_REPORT.md:141`, `README.md:375` |
| `logit [fweight=w]` | `TypeError: _DiscreteBase.fit()` 不接受 `weights` | `FIX_REPORT.md:142`（后续版本已加入权重支持，见 `data/weights.py`） |
| `nbreg, dispersion(constant)` (NB1) | `TypeError: 不接受 dispersion` | `FIX_REPORT.md:142` |
| `ologit/oprobit, vce(robust)` | `ValueError: only cov_type='nonrobust'`（有序模型稳健三明治未写） | `REPORT.md:310` |
| `predict tobit, pr(a,b)` | `UnsupportedError`（SUPPORTED_TYPES 无 `pr`）；Stata 例 `predict double t_pr, pr(17,.)` 给 `[0.910612,0.683815,0.973967]` | `aggregate.json`, `REPORT.md:265` |
| `contrast h.`（Helmert） | 拒绝（仅支持 a/g/r） | `aggregate.json` |
| `pwcompare, mcompare(bonferroni)` | 拒绝一切多重比较校正 | `aggregate.json` |
| `xtunitroot ips/llc` 固定 N 精确临界值 | `UnsupportedError`（需抄 IPS/Table 2） | `GAP_REGISTER.md:387`, `README.md:388` |
| 14 个 `estat` 入口（vce/vce,correlation/ic/gof/hettest/ovtest/vif/imtest/szroeter/summarize/firststage/classification/Pearson/Spearman/linktest）后接不支持的模型 | 拒绝 | `GAP_REGISTER.md:81` |
| `estat trendplots`/`grangerplot`（didregress 后） | 未实现（缺席守卫） | `GAP_REGISTER.md:101` |
| `estat mvtest`（manova 后） | 未实现（`_manovatest` 编译内置无源码） | `GAP_REGISTER.md:181` |
| `GMM C statistic`（`estat endogenous` after gmm） | 阻塞：linearmodels 要求 `initial_weight` 3×3，且 `_iv_gmm_cstat` 为 Mata 内置 | `GAP_REGISTER.md §8.20.47` |
| `estat granger`/`grangerplot`（其他）、`CLR`（weakrobust）、`arimasoc`、`rddensity`、固定 N 临界值 | 拒绝/未实现 | `README.md:375–389` |
| `rd_robust, bandwidth(None)`（自动带宽 CCT 选择器） | 拒绝：实测 h=17.754（mserd），五种构造偏离 10–15%，一种「吻合」证伪为两侧发散均值 | `GAP_REGISTER.md:194,204`, `error.md:917–937` |
| `teffects ipwra`/`ra` 的 AI-robust 方差 | `se/z/p/CI=NaN`, `variance_matches_stata=False`（psmatch ATET 已修，ipwra/ra 仍空） | `GAP_REGISTER.md:190,196,206` |
| `synth`/`synth2` 图形（`figure`/`savegraph`/`show`/`graphlist`）、Stata `frame()`/`symbol()`；`sigf`/`margin`/`bound`/`technique()` 数值不生效 | 拒绝或 `SynthResult.numerically_inactive` | `README.md:386,404–410` |
| `simulate`、`permute, enumerate`、分层/整群 bootstrap | ❌ 不做 | `GAP_REGISTER.md §3.9` |

### H. ❌ / ⬜ 明确未实现的估计命令（Stata 有，westata 没有）

按族紧凑列出（每条含状态；因多无 Stata 捕获结果，不给数字）：

- **受限因变量**：`treatreg`（旧名不实现）、`etregress, ml` ⬜、`heckman, ml` ⬜（`e(se_corrected)=0`）
- **计数/离散选择**：`gnbreg` ⬜、`clogit` ⬜、`mlogit` ⬜、`mprobit`/`hetprobit`/`cloglog` ⬜、`nlogit`/`asmprobit`/`cmxtmixlogit` ❌
- **分位数**：`iqreg` ⬜、`qreg2` ❌；`sqreg`/`bsqreg` VCE 仅分布一致
- **面板**：`xtdpd`/`xtdpdsys` ⬜（系统 GMM 附加矩未实现）、`xtheckman` ⬜、`xtcloglog`/`xtmelogit` ⬜、`xtcointreg` ⬜、`xtfrontier` ⬜、`xtmixed`/`mixed` ❌、`xtabond2` ❌、非平衡面板的 `xttest0` ❌（2.5% 差无法闭合）
- **多方程/系统**：`sureg, isure` ⬜、`nlsur` ⬜、`gmm (expr)` ⬜、`frontier, distribution(truncated/exp)` ⬜、`sem`/`gsem` ❌
- **因果推断**：`didregress` 多期交错 ⬜、`stteffects` ⬜、`csdid`/`drdid` ❌、`rddensity` ⬜（无 ado）、`rcm` 自动选择 ⬜（给定 selected= 精确 1e-7，搜索空间不可读）
- **复杂抽样**：`svy: logistic/probit` ⬜、`svy: tabulate/ratio` ⬜、`svy bootstrap/brr/jackknife` ⬜、`subpop()` ⬜、`poststratify` ⬜、完整 svy（90 文件）❌
- **时间序列**：`svar` ⬜（且 Stata 本身禁止 SVAR 后 `fcast compute` r(498)）、`vecnorm`/`vec_stable` ⬜、`vec_rank` 固定 N 精确临界值 ⬜、`arimasoc` ⬜、`arch` EGARCH/GJR ⚠️（能跑未单独验证）、`vec` 漂移项 ⚠️（westata `[-0.0227,-0.0324]` vs Stata `[-0.0257,-0.0025]`）
- **重抽样**：`simulate` ❌
- **明确排除的子系统**（文件数）：Mata（独立运行时）、SEM/GSEM（62+32）、生存分析 st*（724）、bayes:（96）、mi（210）、DSGE（19）、sspace/ucm/mgarch、绘图、数据管理、Stata 宏语言
- **数据管理/I/O**：`gen`/`replace`/`egen`/`merge`/`reshape`/`collapse`/`use`/`save`/`import` 等全部 ❌，仅有 `ws.read_stata()` 薄封装
- **图形**：`graph twoway`/`bar`/`marginsplot`/`coefplot`/`graph combine` 等全部 ❌；理由：matplotlib 更强

---

## 附：判定档位与证据等级

| 档位 | 相对差上限 | 含义 |
|---|---|---|
| A | ≤1e-9 | 机器精度，可声称完全一致 |
| B | ≤1e-6 | 数值实现差异（收敛/算法），第 7 位起不同 |
| C | ≤1e-3 | 可见差异，第 4 位有效数字起不同 |
| D | ≤1e-2 | 明显不同，需解释 |
| E | >1e-2 | 结论可能不同，必须归因 |

| 证据等级 | 含义 | 当前条目数（registry.yml） |
|---|---|---|
| E3 | 可重放且机器精度 | **59** |
| E2 | 有界可测差异 | **28** |
| E1 | 实质差异或无 Stata 参照 | **15** |

> 注：README/VERIFICATION 中 52 E3/26 E2/9 E1 是 386 点复测早期快照；本清单以当前 registry.yml
> 的 59/28/15 为准，并把 E1/E2 全部逐条列出。文档中的 `retest_gap` 字段还记录了几条 `level: E3`
> 但复测降档的项（如 `etregress`、`qreg`、`qreg, vce(robust)`、`fcast compute` 的多滞后 SE，
> 后者最差 4.5e-3），其数值与原因已并入上文相应族。
