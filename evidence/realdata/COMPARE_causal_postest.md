# 因果 + 后估计：真实数据对比（StataNow 19.5 MP vs westata）

> 数据**仅**来自 `D:\DeskBox\文件夹\计量经济学\python实现\data`。
> 全部数字由 `scripts/_realdata_causal_postest.py` 实跑产出（exit 0）。

## 1. `nsw_dw.dta`（N=445）

| Stata 命令 | Stata e(b) / SE | westata 调用 / 结果 | 差距 |
|---|---|---|---|
| `teffects psmatch (re78) (treat age education black hispan), atet` | `1667.43054689`, se `716.27411164` | `ws.teffects_psmatch(re78,treat,[age,education,black,hispanic],estimand='atet')` → `ate=1667.4305468918888`, `se=714.8537156456437` | b ~4e-16（精确）；**SE 相对差 0.20%**。注意结果里的 `variance_matches_stata=True` 在此数据上具误导性 |
| `teffects nnmatch (re78 age education) (treat), atet nneighbor(1)` | `2070.84229669`, se `707.2278524` | `ws.teffects_nnmatch(...,estimand='atet',nneighbor=1)` → `ate=2070.8422966880585`, `se=NaN` | b ~1e-15；**SE 未复现（NaN）** |
| `teffects ipw (re78) (treat age education)` | `[1620.017865, 4564.87661, ...logit系数]`, se `[638.81978, 340.88623, ...]` | `ws.IPW.from_variables('re78','treat',df,covariates=['age','education']).fit()` → ATE `1620.0178654587053`, se `638.8197799534746`, POmean0 `(4564.876614845668, 340.8862312465237)` | b/SE 全部 ≤3.5e-11；Stata 处理模型 logit 系数 westata 不暴露 → 不可比 |
| `teffects ra (re78 age education) (treat)` | `1635.63833898`, se `643.68057128` | `ws.teffects_ra(...)` → `ate=1635.638338982877`, `se=643.6775263518755` | b ~2e-15；**SE 差 4.7e-6**；Stata 冗余的结果模型系数 westata 不暴露 |

## 2. `smoking.dta` — `tsset state year; synth cigsale lnincome beer age15to24 retprice, trunit(3) trperiod(1989)`

- `e(V_matrix)` 对角 `[0.02017586, 0.25958848, 0.07051095, 0.64972471]`：westata 全等（max rel 3.9e-12）
- `X_balance`：精确（gap 0）
- `W` 权重：精确（Colorado .555, Connecticut .306, Delaware .105, Nevada .034）
- `Y_synthetic`（31 期）：精确（~2e-16）
- **RMSPE：Stata 10.50086835 vs westata 10.50144997，相对差 5.54e-5（0.0055%）** —— 唯一差异项

## 3. `basque.dta` — `tsset regionno year; synth gdpcap invest popdens sec_agriculture school_illit school_med, trunit(17) trperiod(1975)`

- `V_matrix` 对角 max rel 1.14e-13；`X_balance` 精确
- `W`：精确（region5 .582, region14 .418）
- RMSPE：Stata `0.4279382116` vs westata `0.4279382121`，rel 1.24e-9（无实质差异）

## 4. `grilic.dta` — `regress lnw s expr tenure iq` 及后估计（N=758）

| 命令 | Stata | westata | 差距 |
|---|---|---|---|
| `regress lnw s expr tenure iq` | b: s=.09471614911, expr=.03903239849, tenure=.03629043992, iq=.003883839347, _cons=3.87951613 | `ws.Regress.from_formula(...).fit()` | b max rel 1.06e-13，SE max rel 1.8e-15（`_cons`→`Intercept` 显式对齐） |
| `test s expr` | r(F)=103.85226585354133, df=2, df_r=753, p=1.4731061485556718e-40 | `ws.test_as_stata(reg,'s expr')` statistic=103.85226585353995, df=2, df_denom=753, p=1.4731061485567809e-40 | 1.3e-14，全等 |
| `lincom s - expr` | r(estimate)=.05568375062, se=.008515075386, t=6.539431314, p=1.139313804e-10, CI [.03896764098,.07239986026] | `ws.lincom_as_stata(reg,'s - expr')` | max rel 4.4e-12，全等 |
| `nlcom _b[s]/_b[expr]` | r(table) b=2.426603355, se=.4080403188, z=5.946969559, p=2.73152185e-9, CI [1.626859025,3.226347684] | `ws.nlcom(reg,'_b[s]/_b[expr]')` | max rel 1.8e-8（由 p 值驱动） |
| `margins, dydx(s)` | b=.09471614911, se=.006799218931, t=13.93044555, p=2.05618988e-39, CI [.08136847056,.1080638277] | `ws.margins(reg,dydx='s')` | max rel 2.1e-14，全等 |

## 5. `munnell.dta` — `xtset state year`，`xtreg fe/re` 与 `hausman`（N=816，48 组）

**xtreg fe**：Stata b `lnk1=-.1115453823, lnk2=.09495371062, lnlabor=.8555938961, t=.005529936285, _cons=4.56533069`；SE `[.02636417,.02889399,.02461372,.00074574,.26060231]`。
westata `PanelRegressFE.from_formula(...).fit()` **完全一致**（b max rel 1.4e-14，SE max rel 3.4e-11）。

**xtreg re**：
- Stata b `lnk1=-.03156927385, lnk2=.2120305776, lnlabor=.818447631, t=.001284938391, _cons=2.852386885`；SE `[.02354995,.02379610,.02210109,.00049301,.14433670]`
- westata b `[-.03212250,.21083546,.81938210,.00130979,2.86361662]`；SE `[.02356660,.02386681,.02213574,.00049457,.14518342]`
- **差距：全部 5 个 RE 系数与 SE 都不同** —— b rel `0.11%–1.90%`（t 1.90%、lnk1 1.72%），SE rel `0.07%–0.58%`
- 根因：westata RE 用 Swamy-Arora 默认方差分量；Stata 在该数据上用不同的 theta/sigma_e 分解（westata rho=.8265 与 Stata 打印的 rho 吻合，但系数不同）

**hausman fe re**：
- Stata `chi2=175.6772666, df=4, p=6.32e-37`；系数表 b=FE、B=RE（Stata 值）、`SE=sqrt(diag(Vfe-Vre))=[.011852,.016389,.010834,.0005595]`
- westata `ws.hausman(fe,re_fit)`：`chi2=171.7898895`（**差 2.26%**），df=4，`p=4.32e-36`；(b) 与 FE 精确一致；(B) 用 westata 的 RE 系数 → 全不同（0.11%–1.90%）；(b-B) 与 SE 也不同（SE rel 0.25%–0.66%）
- `hausman fe re, constant`：Stata `chi2=175.6772666, df=5, p=4.48e-36`，_cons diff=1.712944, se=.2169804；westata `chi2=171.7898895`（同样 2.26% 差），df=5，`p=3.03e-35`，_cons diff=1.701714, se=.2164147
- 根因：hausman 的 chi2 差是 **RE 系数不一致的下游结果**，不是独立的 hausman bug。westata 把常数标 `Intercept` 而 Stata 用 `_cons`（已显式对齐）。两边都报 `V_b-V_B` 非正定，与 Stata 一致。

## 注意事项

1. 数据列名是 `hispanic`，Stata 命令用缩写 `hispan`，westata 用完整列名。
2. synth 比较中 W 权重完全一致，所以 Y_synthetic/X_balance 相等是预期；smoking 的 RMSPE 仍有 5.5e-5 的微小优化器差异。
3. teffects IPW/RA 中 Stata 的 e(b) 含 nuisance logit/结果模型系数，westata 公共结果对象不暴露 → 标为不可比。
4. psmatch 的 SE 差 0.2%，但结果标志 `variance_matches_stata=True`，具误导性。
