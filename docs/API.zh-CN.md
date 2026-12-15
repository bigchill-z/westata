# westata —— 完整 API 参考

_westata 版本: 0.7.23 · 生成脚本 `docs/render_api_reference.py`_

`westata` 的全部公开名称，逐项给出对应的 Stata 指令、功能说明，以及一段可照抄运行、并附**真实返回值**的示例。

签名与示例输出均直接取自代码，因此与你手上这一版一致。

示例作用于一个 200 行的数据框 `base`，其列为 `y x1 x2 x3 yb ycnt ycens lo hi y1 y2 firm year ypanel treat ytreat sel yselect`，作用域内另有 `ws`、`np`、`pd`。

## 目录

- **稳健标准误** — [Stata `robust` 与 `HC0`/`HC1` 的对应关系](#稳健标准误stata-的-robust-与-hc0hc1-的对应关系)
- **线性模型与工具变量** — [`Regress`](#regress), [`RegressHighDimFixedEffects`](#regresshighdimfixedeffects), [`PanelRegressFE`](#panelregressfe), [`PanelRegressRE`](#panelregressre), [`PanelRegressBE`](#panelregressbe), [`PanelRegressFD`](#panelregressfd), [`IV2SLS`](#iv2sls), [`IVLIML`](#ivliml), [`IVGMM`](#ivgmm), [`PanelIVRegress`](#panelivregress), [`PanelGls`](#panelgls), [`PanelPcse`](#panelpcse), [`PanelAbond`](#panelabond), [`ErrorsInVariablesRegress`](#errorsinvariablesregress), [`SeeminglyUnrelatedRegress`](#seeminglyunrelatedregress), [`MultivariateRegress`](#multivariateregress), [`RobustRegress`](#robustregress), [`QuantileRegress`](#quantileregress), [`BootstrappedQuantileRegress`](#bootstrappedquantileregress), [`SimultaneousQuantileRegress`](#simultaneousquantileregress), [`NeweyWestResults`](#neweywestresults), [`Nl`](#nl)
- **离散选择、计数与受限因变量** — [`Logit`](#logit), [`Probit`](#probit), [`OrderedLogit`](#orderedlogit), [`OrderedProbit`](#orderedprobit), [`Poisson`](#poisson), [`NegativeBinomial`](#negativebinomial), [`NegativeBinomialNB1`](#negativebinomialnb1), [`ZeroInflatedPoisson`](#zeroinflatedpoisson), [`ZeroInflatedNegativeBinomial`](#zeroinflatednegativebinomial), [`TruncatedPoisson`](#truncatedpoisson), [`TruncatedNegativeBinomial`](#truncatednegativebinomial), [`Tobit`](#tobit), [`TruncatedRegress`](#truncatedregress), [`IntervalRegress`](#intervalregress), [`Heckman`](#heckman), [`EndogenousTreatmentRegress`](#endogenoustreatmentregress), [`Frontier`](#frontier), [`PanelLogit`](#panellogit), [`PanelProbit`](#panelprobit), [`PanelPoisson`](#panelpoisson), [`PanelNbRegress`](#panelnbregress), [`PanelTobit`](#paneltobit)
- **时间序列、多元与面板单位根** — [`ARIMA`](#arima), [`GARCH`](#garch), [`VAR`](#var), [`VECM`](#vecm), [`PanelUnitroot`](#panelunitroot), [`IpsResults`](#ipsresults), [`LlcResults`](#llcresults), [`UnitRootResults`](#unitrootresults), [`Manova`](#manova), [`ManovaResults`](#manovaresults)
- **处理效应与调查数据** — [`DIDRegress`](#didregress), [`PanelDIDRegress`](#paneldidregress), [`TreatmentEffectResults`](#treatmenteffectresults), [`IPW`](#ipw), [`AIPW`](#aipw), [`NearestNeighbourMatching`](#nearestneighbourmatching), [`RegressionAdjustment`](#regressionadjustment), [`SurveyDesign`](#surveydesign), [`SurveyMean`](#surveymean), [`SurveyTotal`](#surveytotal), [`SurveyProportion`](#surveyproportion), [`SurveyRegress`](#surveyregress), [`SurveyLogit`](#surveylogit)
- **重抽样** — [`Bootstrap`](#bootstrap), [`Jackknife`](#jackknife), [`Permute`](#permute)
- **后估计函数** — [`testnl`](#testnl), [`lrtest`](#lrtest), [`hausman`](#hausman), [`contrast`](#contrast), [`pairwise_compare`](#pairwise_compare), [`nlcom`](#nlcom), [`margins`](#margins), [`estat_classification`](#estat_classification), [`estat_endogenous`](#estat_endogenous), [`estat_firststage`](#estat_firststage), [`estat_gof`](#estat_gof), [`estat_hettest`](#estat_hettest), [`estat_ic`](#estat_ic), [`estat_imtest`](#estat_imtest), [`estat_overid`](#estat_overid), [`estat_ovtest`](#estat_ovtest), [`estat_summarize`](#estat_summarize), [`estat_vce`](#estat_vce), [`estat_vif`](#estat_vif), [`estat_auc`](#estat_auc), [`estat_esize`](#estat_esize), [`estat_moran`](#estat_moran), [`estat_mundlak`](#estat_mundlak), [`estat_szroeter`](#estat_szroeter), [`estat_weakrobust`](#estat_weakrobust), [`linktest`](#linktest), [`suest`](#suest), [`newey_west`](#newey_west), [`unitroot`](#unitroot), [`levin_lin_chu`](#levin_lin_chu), [`im_pesaran_shin`](#im_pesaran_shin), [`check_time_spacing`](#check_time_spacing), [`parse_exp_list`](#parse_exp_list), [`normalize_weights`](#normalize_weights), [`ereturn_list`](#ereturn_list), [`estat_bgodfrey`](#estat_bgodfrey), [`estat_corrgram`](#estat_corrgram), [`estat_dwatson`](#estat_dwatson), [`f_test`](#f_test), [`first_stage`](#first_stage), [`get_influence`](#get_influence), [`t_test`](#t_test), [`wntestq`](#wntestq)
- **已拟合结果对象** — [`StataResults`](#stataresults), [`params`](#params), [`bse`](#bse), [`pvalues`](#pvalues), [`tvalues`](#tvalues), [`zvalues`](#zvalues), [`fvalue`](#fvalue), [`llf`](#llf), [`aic`](#aic), [`bic`](#bic), [`nobs`](#nobs), [`df_model`](#df_model), [`df_resid`](#df_resid), [`dist`](#dist), [`model_name`](#model_name), [`cov_type`](#cov_type), [`cov`](#cov), [`e`](#e), [`fittedvalues`](#fittedvalues), [`resid`](#resid), [`rsquared`](#rsquared), [`rsquared_adj`](#rsquared_adj), [`model_data`](#model_data), [`converged`](#converged), [`iterations`](#iterations), [`grad_norm`](#grad_norm), [`param_names`](#param_names), [`test`](#test), [`lincom`](#lincom), [`predict`](#predict), [`summary`](#summary), [`wald_test`](#wald_test), [`cov_params`](#cov_params), [`conf_int`](#conf_int), [`fitted_series`](#fitted_series), [`level`](#level), [`model`](#model), [`odds_ratios`](#odds_ratios), [`resid_series`](#resid_series), [`response_name`](#response_name), [`stata_cov_params`](#stata_cov_params), [`stata_factor_terms`](#stata_factor_terms), [`stata_param_names`](#stata_param_names), [`stata_params`](#stata_params)
- **错误与支撑类型** — [`WestataError`](#westataerror), [`ConsistencyError`](#consistencyerror), [`ConvergenceError`](#convergenceerror), [`FormulaError`](#formulaerror), [`UnsupportedError`](#unsupportederror), [`WeightError`](#weighterror), [`ExpListError`](#explisterror), [`PackageNotFoundError`](#packagenotfounderror), [`StoredResults`](#storedresults), [`WeightSpec`](#weightspec), [`WEIGHT_TYPES`](#weight_types), [`SSC`](#ssc), [`VceMatrix`](#vcematrix), [`ParsedExpressionList`](#parsedexpressionlist), [`WaldTest`](#waldtest), [`LincomResults`](#lincomresults), [`IcResults`](#icresults), [`VifResults`](#vifresults), [`MarginsResults`](#marginsresults), [`GofResults`](#gofresults), [`ClassificationResults`](#classificationresults), [`HetTestResults`](#hettestresults), [`ImTestResults`](#imtestresults), [`OvTestResults`](#ovtestresults), [`EndogenousResults`](#endogenousresults), [`FirstStageResults`](#firststageresults), [`OverIdResults`](#overidresults), [`LRTestResults`](#lrtestresults), [`HausmanResults`](#hausmanresults)
- **其他名称** — [`AcTable`](#actable), [`AcprTable`](#acprtable), [`Areg`](#areg), [`AucResults`](#aucresults), [`AvPlotTable`](#avplottable), [`AvPlotsTable`](#avplotstable), [`BgTestResults`](#bgtestresults), [`Breitung`](#breitung), [`BreitungResults`](#breitungresults), [`ContrastResult`](#contrastresult), [`ContrastResults`](#contrastresults), [`Correlogram`](#correlogram), [`CprTable`](#cprtable), [`DFGLSResults`](#dfglsresults), [`DurbinWatsonResults`](#durbinwatsonresults), [`EReturn`](#ereturn), [`EffectSizeResults`](#effectsizeresults), [`EndogScoreResults`](#endogscoreresults), [`FcastResults`](#fcastresults), [`Fisher`](#fisher), [`FisherResults`](#fisherresults), [`GeneralizedNegBinRegress`](#generalizednegbinregress), [`Hadri`](#hadri), [`HadriResults`](#hadriresults), [`HarrisTzavalis`](#harristzavalis), [`HarrisTzavalisResults`](#harristzavalisresults), [`IRF_GRAPH_STATISTICS`](#irf_graph_statistics), [`IRF_STATISTICS`](#irf_statistics), [`IVSVAR`](#ivsvar), [`ImpulseResponse`](#impulseresponse), [`IrfResults`](#irfresults), [`IrfSeries`](#irfseries), [`IrfStore`](#irfstore), [`IrfTable`](#irftable), [`IvSvarResults`](#ivsvarresults), [`JohansenResults`](#johansenresults), [`KpssResults`](#kpssresults), [`LfitResults`](#lfitresults), [`LinkTestResults`](#linktestresults), [`LmarResults`](#lmarresults), [`Lvr2Table`](#lvr2table), [`MTEST_METHODS`](#mtest_methods), [`MTestResults`](#mtestresults), [`MarginsTable`](#marginstable), [`MoranResults`](#moranresults), [`MultinomialLogit`](#multinomiallogit), [`MundlakResults`](#mundlakresults), [`Newey`](#newey), [`NnmatchResults`](#nnmatchresults), [`OverlapTable`](#overlaptable), [`PacTable`](#pactable), [`PanelDesResults`](#paneldesresults), [`PanelOveridResults`](#paneloveridresults), [`PanelRegressMLE`](#panelregressmle), [`PanelRegressPA`](#panelregresspa), [`PanelSerialResults`](#panelserialresults), [`PanelSetResults`](#panelsetresults), [`PanelSumResults`](#panelsumresults), [`PanelTest0Results`](#paneltest0results), [`PanelUnitRootResults`](#panelunitrootresults), [`PlaceboResults`](#placeboresults), [`PlaceboRow`](#placeborow), [`PortmanteauResults`](#portmanteauresults), [`Prais`](#prais), [`PraisResults`](#praisresults), [`PsmatchResults`](#psmatchresults), [`PwCompareTable`](#pwcomparetable), [`RDBWSelect`](#rdbwselect), [`RDBWSelectResults`](#rdbwselectresults), [`RDDensity`](#rddensity), [`RDDensityResults`](#rddensityresults), [`RDFuzzy`](#rdfuzzy), [`RDFuzzyResults`](#rdfuzzyresults), [`RDMC`](#rdmc), [`RDMCPlot`](#rdmcplot), [`RDMCPlotResults`](#rdmcplotresults), [`RDMCResults`](#rdmcresults), [`RDMS`](#rdms), [`RDMSResults`](#rdmsresults), [`RDPlot`](#rdplot), [`RDPlotResults`](#rdplotresults), [`RDRBoundsResults`](#rdrboundsresults), [`RDRandInfResults`](#rdrandinfresults), [`RDRobust`](#rdrobust), [`RDRobustResults`](#rdrobustresults), [`RDSensitivityResults`](#rdsensitivityresults), [`RDWinSelectResults`](#rdwinselectresults), [`RcmResults`](#rcmresults), [`RdRobustResults`](#rdrobustresults), [`RegFResults`](#regfresults), [`RegressionControlMethod`](#regressioncontrolmethod), [`RvfTable`](#rvftable), [`RvpTable`](#rvptable), [`SUPPORTED_TYPES`](#supported_types), [`SuestResults`](#suestresults), [`SummarizeResults`](#summarizeresults), [`SummarizeTable`](#summarizetable), [`Synth`](#synth), [`Synth2`](#synth2), [`Synth2Results`](#synth2results), [`SynthResults`](#synthresults), [`SzroeterResults`](#szroeterresults), [`SzroeterTable`](#szroetertable), [`TreatmentEffectsNnmatch`](#treatmenteffectsnnmatch), [`TreatmentEffectsPsmatch`](#treatmenteffectspsmatch), [`TreatmentEffectsRa`](#treatmenteffectsra), [`TreatmentEffectsRaResults`](#treatmenteffectsraresults), [`VARResults`](#varresults), [`VECMResults`](#vecmresults), [`VarBasic`](#varbasic), [`VarGrangerResults`](#vargrangerresults), [`VarSocResults`](#varsocresults), [`VarStableResults`](#varstableresults), [`VarWleResults`](#varwleresults), [`VecRankResults`](#vecrankresults), [`VecStableResults`](#vecstableresults), [`WeakRobustResults`](#weakrobustresults), [`ac_table`](#ac_table), [`acpr_table`](#acpr_table), [`adjust_pvalues`](#adjust_pvalues), [`av_table`](#av_table), [`avplots_table`](#avplots_table), [`breitung`](#breitung), [`correlogram`](#correlogram), [`cpr_table`](#cpr_table), [`df_gls`](#df_gls), [`dfuller`](#dfuller), [`diagnostic_plots`](#diagnostic_plots), [`endog_regf_test`](#endog_regf_test), [`endog_score_test`](#endog_score_test), [`estat_bdecomp`](#estat_bdecomp), [`estat_bootstrap`](#estat_bootstrap), [`estat_granger`](#estat_granger), [`estat_ptrends`](#estat_ptrends), [`etable_as_stata`](#etable_as_stata), [`fcast_compute`](#fcast_compute), [`fcast_graph`](#fcast_graph), [`fisher`](#fisher), [`format_ereturn_list`](#format_ereturn_list), [`hadri`](#hadri), [`harris_tzavalis`](#harris_tzavalis), [`irf_cgraph`](#irf_cgraph), [`irf_graph`](#irf_graph), [`irf_ograph`](#irf_ograph), [`irf_series`](#irf_series), [`irf_store`](#irf_store), [`irf_table`](#irf_table), [`ivsvar`](#ivsvar), [`kpss`](#kpss), [`lincom_as_stata`](#lincom_as_stata), [`lvr2_table`](#lvr2_table), [`pac_table`](#pac_table), [`panel_describe`](#panel_describe), [`panel_description`](#panel_description), [`panel_overid`](#panel_overid), [`panel_serial`](#panel_serial), [`panel_set`](#panel_set), [`panel_summarize`](#panel_summarize), [`panel_test0`](#panel_test0), [`plotting`](#plotting), [`pperron`](#pperron), [`prais`](#prais), [`prais_winsten`](#prais_winsten), [`rcm`](#rcm), [`rd_fuzzy`](#rd_fuzzy), [`rdbwdensity`](#rdbwdensity), [`rdbwselect`](#rdbwselect), [`rddensity`](#rddensity), [`rdmc`](#rdmc), [`rdmcplot`](#rdmcplot), [`rdms`](#rdms), [`rdplot`](#rdplot), [`rdrandinf`](#rdrandinf), [`rdrbounds`](#rdrbounds), [`rdrobust`](#rdrobust), [`rdsensitivity`](#rdsensitivity), [`rdwinselect`](#rdwinselect), [`relabel_cov_type`](#relabel_cov_type), [`render_estimates_table`](#render_estimates_table), [`render_esttab`](#render_esttab), [`rvf_table`](#rvf_table), [`rvp_table`](#rvp_table), [`summarize`](#summarize), [`supported_types`](#supported_types), [`synth`](#synth), [`synth2`](#synth2), [`tebalance_box`](#tebalance_box), [`tebalance_density`](#tebalance_density), [`teoverlap`](#teoverlap), [`test_as_stata`](#test_as_stata), [`treatment_balance_summarize`](#treatment_balance_summarize), [`treatment_effects_nnmatch`](#treatment_effects_nnmatch), [`treatment_effects_psmatch`](#treatment_effects_psmatch), [`treatment_effects_ra`](#treatment_effects_ra), [`var_granger`](#var_granger), [`var_lmar`](#var_lmar), [`var_select_order`](#var_select_order), [`var_stable`](#var_stable), [`var_wle`](#var_wle), [`varbasic`](#varbasic), [`varstable_table`](#varstable_table), [`vec_lmar`](#vec_lmar), [`vec_rank`](#vec_rank), [`vec_stable`](#vec_stable)

## 稳健标准误：Stata 的 `robust` 与 `HC0`/`HC1` 的对应关系

> **把稳健标准误与 Stata 对比之前，先读这一节。**
> 同一个 Stata 选项名，在不同命令里对应**不同的小样本因子**；
> 弄混会得到看起来合理、但在第三位就错了的标准误。

### 对应表

| Stata | 对应 westata | 原因 |
|---|---|---|
| `regress ..., vce(robust)` | **`cov_type="HC1"`** | Stata 的 `regress` 乘了 `n/(n-k)` |
| `regress ..., vce(robust) small` | Stata 不接受 | `small` 是 ivregress 专属选项 |
| `ivregress ..., vce(robust)` | **`cov_type="HC0"`** | Stata 的 `ivregress` 默认**不**乘 `n/(n-k)` |
| `ivregress ..., vce(robust) small` | `cov_type="HC1"` | 加 `small` 后 Stata 才乘该因子 |
| `sureg ..., cov_type="robust"` | 字面量 `"robust"` | 其 sandwich 来自 `_reg3robust`，是独立实现，不是 HC1 |

### 面板估计量：`vce(robust)` 与 `vce(cluster id)` 是同一个数

第三种情形，也是最容易让人诧异的：对 `xtreg ..., fe`，
Stata 的 `vce(robust)` 与 `vce(cluster id)` 产生**完全相同**的标准误——
因为固定效应已经被组内去均值，稳健 VCE 天然就是按组聚类的。
40×10 平衡面板实测：

```
xtreg y x1, fe                      0.05440432377516
xtreg y x1, fe vce(robust)          0.05229223550829
xtreg y x1, fe vce(cluster sid)     0.05229223550829   <- 与 robust 完全相同
```

`PanelOLS` 三者全部命中，并且对 `robust` 与 `HC1` 都报 `cov_type="robust"`——
因为在这个族里它们**确实是同一个估计量**，HC0/HC1 并不指向另一种修正。
不要把面板结果上的 `cov_type="robust"` 读作「HC1」，
而应读作「面板稳健 VCE，对 `fe` 而言等于按个体聚类」。

### 实测数据

`grilic.dta` 上 `s` 的标准误：

```
reg lnw s expr, vce(robust)                     0.00638056877997
    westata .fit(cov_type="HC1")               0.00638056877997   <- 命中
    westata .fit(cov_type="HC0")               0.00636792980662   <- 不命中

ivregress 2sls lnw expr (s = rns mrt), vce(robust)   0.04061066342746
    westata .fit(cov_type="HC0")                     0.04061066342742   <- 命中
    westata .fit(cov_type="HC1")                     0.04069126687443   <- 不命中
```

**注意两个命令族对同一个拼写取了相反的形态**：
`regress` 是 HC1，`ivregress` 是 HC0。

### 直接写 `cov_type="robust"`

也可以直接用 Stata 的写法，包内按命令族解析，省去记表：

```python
ws.OLS.from_formula("lnw ~ s + expr", df).fit(cov_type="robust").cov_type      # 'HC1'
ws.IV2SLS.from_formula("lnw ~ expr + [s ~ rns + mrt]", df).fit(
    cov_type="robust"
).cov_type                                                                    # 'HC0'
```

结果对象存的是**规范名**，不是你输入的别名——
回显 `"robust"` 只会重新制造这一节要消除的混淆。

### 被拒绝的选项及原因

`cov_type="HC2"`/`"HC3"` 对 IV 估计量会报错：Stata 的 `ivregress`
没有杠杆校正的稳健 VCE，把 HC0 的数字贴成 HC2 标签是**伪造**
而非近似。`e(df_r)` 存 `N` 是同类原因——Stata 在未给 `small`
时留空，而 statsmodels 的接口无法表示「存的缺失值」。

## 线性模型与工具变量

### `Regress`

**Stata 指令:** `regress y x1 x2`

普通最小二乘，即 Stata 的 `regress`。打印系数、标准误、t 值、p 值与置信区间，以及方差分析与拟合区块（`N`、`F`、`R²`、调整 `R²`、Root MSE）。它是整个线性族的参照实现：小样本修正、`df_r` 约定与平方和区块遵循 `[R] regress`，封装后端的各估计量沿用这些约定，而不另行推导。

**签名**

```python
ws.Regress(endog: 'Any', exog: 'Any', *, weights: 'Any' = None, weight_type: 'str | None' = None, param_names: 'Sequence[str] | None' = None) -> 'None'
```

**`Regress.from_formula`**

```python
Regress.from_formula(formula: 'str', data: 'pd.DataFrame', *, weights: 'Any' = None, weight_type: 'str | None' = None, subset: 'Any' = None) -> "'Regress'"
```

**`Regress.fit`**

```python
Regress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, level: 'float | None' = None, beta_requested: 'bool' = False, tsscons: 'bool' = False, mse1: 'bool' = False) -> 'StataResults'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

      Source |       SS           df       MS      Number of obs   =       200
-------------+----------------------------------   F(2, 197)       =     91.00
       Model |  200.183699         2  100.091849   Prob > F        =    0.0000
    Residual |  216.683448       197  1.09991598   R-squared       =    0.4802
-------------+----------------------------------   Adj R-squared   =    0.4749
       Total |  416.867146       199  2.09480978   Root MSE        =    1.0488

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8406445   .0724711    11.60   0.000     .6977258    .9835633
          x2 |   -.512087   .0748223    -6.84   0.000    -.6596425   -.3645315
       _cons |   1.005003   .0744285    13.50   0.000     .8582236    1.151781
------------------------------------------------------------------------------
```

**注意:** `regress` 不存总平方和，因此没有 `e(tss)`：`SS_total` 行由 `mss + rss` 重构。在含常数项的模型中该分解可加，所以这一步是精确的。

### `RegressHighDimFixedEffects`

**Stata 指令:** `reghdfe y x1 x2, absorb(firm year)`

高维固定效应 OLS，即 Stata 的 `reghdfe`。固定效应区块写在公式中 `|` 之后（`'y ~ x1 + x2 | firm + year'`），吸收由 PyFixest 的交替投影完成。`cov_type` 只接受 `nonrobust`、`HC0`、`HC1` 与 `cluster`：`HC2`/`HC3` 需要完整虚拟变量设计的杠杆值，而后端对吸收模型不提供该量，因此直接拒绝，不做近似。 它可以预测：`xb`（默认）是线性预测值**加上**吸收的固定效应，`d` 单独给出吸收效应，`residuals`/`dresiduals` 由二者推出——依据 `areg_p.ado:147-158`（同一估计器，只吸收一个维度）。

**签名**

```python
ws.RegressHighDimFixedEffects(formula: 'str', data: 'pd.DataFrame', *, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`RegressHighDimFixedEffects.from_formula`**

```python
RegressHighDimFixedEffects.from_formula(formula: 'str', data: 'pd.DataFrame', *, weights: 'Any' = None, weight_type: 'str | None' = None, subset: 'Any' = None) -> "'RegressHighDimFixedEffects'"
```

**`RegressHighDimFixedEffects.fit`**

```python
RegressHighDimFixedEffects.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.RegressHighDimFixedEffects.from_formula('y ~ x1 + x2 | firm + year', base).fit().summary(style='stata')
```

**输出**

```text
(MWFE estimator converged in 1 iterations)

HDFE Linear regression                            Number of obs     =        200
Absorbing 2 HDFE groups                           F(   2,     154)  =      64.05
                                                  Prob > F          =     0.0000
                                                  R-squared         =     0.6125
                                                  Adj R-squared     =     0.4992
                                                  Within R-sq.      =     0.4541
                                                  Root MSE          =     1.0242

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7872055   .0809428     9.73   0.000     .6273039    .9471072
          x2 |  -.4812685   .0857135    -5.61   0.000    -.6505945   -.3119426

Absorbed degrees of freedom:
-----------------------------------------------------+
 Absorbed FE | Categories  - Redundant  = Num. Coefs |
-------------+---------------------------------------|
        firm |         45           1         44     |
        year |         45           1         44     |
-----------------------------------------------------+
```

**注意:** `e(rank)` 计入每一个被吸收的固定效应参数，因此大于 `len(results.params)`；`e(df_m)` 只计报告的斜率。当给出 `weight_type='pweight'` 而未显式指定 `cov_type` 时，`fit` 选择 HC1——Stata 的 `pweight` 意味着 `vce(robust)`。`predict` 没有为 `reghdfe` 注册任何类型，因此无法经由它做预测。 吸收**多于一个维度**时预测会被拒绝：多路效应只在相差一个归一化常数的意义下可识别，因此拒绝信息会说明这一点，而不是让读者以为该估计器根本不能预测。

### `PanelRegressFE`

**Stata 指令:** `xtreg ypanel x1 x2, fe`

固定效应面板回归，即 Stata 的 `xtreg, fe`。`fit(entity_effects=True)` 是默认值。公式与 `Regress` 完全一样地隐含常数项，因此尽管组内变换会吸收它，`e(b)` 仍含 `Intercept`；要对应 Stata 的 `noconstant`，请写 `'ypanel ~ x1 + x2 - 1'`。含缺失值的行在估计之前被整行剔除，所以 `e(N)` 可能小于 `len(data)`；汇总还会打印 `sigma_u`/`sigma_e`/`rho` 区块与「所有 `u_i` 为零」的 F 检验。 系数按**公式书写顺序**排列、常数项在最后，与 Stata 的 `e(b)` 一致；patsy 的设计矩阵是字母序，因此这个顺序是从公式还原出来的，而不是照列名读。

**签名**

```python
ws.PanelRegressFE(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressFE.from_formula`**

```python
PanelRegressFE.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressFE'"
```

**`PanelRegressFE.fit`**

```python
PanelRegressFE.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, *, entity_effects: 'bool' = True, time_effects: 'bool' = False, wls: 'bool' = False, sa: 'bool' = False, iterate: 'int | None' = None, tolerance: 'float | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelRegressFE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

Fixed-effects (within) regression               Number of obs     =        200
Group variable: firm                            Number of groups  =         40

R-squared:                                      Obs per group:
     Within  = 0.3670                                         min =          5
     Between = 0.2358                                         avg =        5.0
     Overall = 0.2956                                         max =          5

                                                F(2, 158)         =      45.79
corr(u_i, Xb) = 0.0844                          Prob > F          =     0.0000

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7088762   .0749043     9.46   0.000     .5609333    .8568191
          x2 |  -.1092899   .0816583    -1.34   0.183    -.2705726    .0519929
       _cons |   .8444225   .0703358    12.01   0.000     .7055029    .9833422
-------------+----------------------------------------------------------------
     sigma_u |  .90040934
     sigma_e |  .99008668
         rho |  .45267062   (fraction of variance due to u_i)
------------------------------------------------------------------------------
F test that all u_i=0: F(39, 158) = 4.10                     Prob > F = 0.0000
```

**注意:** 类文档中记录了一处刻意偏离：在 `cov_type='cluster'` 下，westata 把 `e(df_m)` 存为斜率个数、把 `e(rank)` 存为 `len(e(b))`，而聚类下的 Stata 两个值都小一（类文档字符串载有 StataNow 19.5 的实测数据）。`e(F)`、`e(df_b)` 与 `e(df_r)` 是一致的——只有这两个标签不同；若照抄 Stata，打印出的 F 标签会与其旁的 p 值自相矛盾。

### `PanelRegressRE`

**Stata 指令:** `xtreg ypanel x1 x2, re`

随机效应 GLS，即 Stata 的 `xtreg, re`。方差成分来自后端默认的 Swamy-Arora 估计量；可选的小样本修正被刻意关闭，使估计量严格等于该文档化的默认式。汇总给出 `sigma_u`、`sigma_e`、`rho` 以及 `u_i` 与线性指数的相关系数，表头是 Wald 卡方检验而非 `xtreg, fe` 所打印的 F；`e(theta)` 保存拟合所用的准去均值系数。

**签名**

```python
ws.PanelRegressRE(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressRE.from_formula`**

```python
PanelRegressRE.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressFE'"
```

**`PanelRegressRE.fit`**

```python
PanelRegressRE.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, *, entity_effects: 'bool' = False, time_effects: 'bool' = False, wls: 'bool' = False, sa: 'bool' = False, cre: 'bool' = False, nomeans: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelRegressRE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

Random-effects GLS regression                   Number of obs     =        200
Group variable: firm                            Number of groups  =         40

R-squared:                                      Obs per group:
     Within  = 0.3669                                         min =          5
     Between = 0.2363                                         avg =        5.0
     Overall = 0.2957                                         max =          5

                                                Wald chi2(2)      =     101.64
corr(u_i, X) = 0 (assumed)                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7277599    .073114     9.95   0.000     .5844592    .8710606
          x2 |   -.119745   .0784768    -1.53   0.127    -.2735566    .0340667
       _cons |   .8440041   .1428722     5.91   0.000     .5639798    1.124028
-------------+----------------------------------------------------------------
     sigma_u |  .78751004
     sigma_e |  .99008668
         rho |  .38750008   (fraction of variance due to u_i)
------------------------------------------------------------------------------
```

### `PanelRegressBE`

**Stata 指令:** `xtreg ypanel x1 x2, be`

组间估计量，即 Stata 的 `xtreg, be`。在实体均值上做一次 OLS，因此 40 个实体、200 行的面板实际是在 40 个观测上估计：`e(N)` 是真正被消费的组均值个数，`e(df_r) = n_entities - K`。`e()` 存有三个面板 R²（`r2_b`、`r2_o`、`r2_w`），但没有 `sigma_u`/`sigma_e`/`rho` 区块：对均值做回归没有组内变异可供分解。

**签名**

```python
ws.PanelRegressBE(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressBE.from_formula`**

```python
PanelRegressBE.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressFE'"
```

**`PanelRegressBE.fit`**

```python
PanelRegressBE.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, *, entity_effects: 'bool' = False, time_effects: 'bool' = False, wls: 'bool' = False, sa: 'bool' = False, cre: 'bool' = False, nomeans: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelRegressBE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

Between regression (regression on group means)  Number of obs     =        200
Group variable: firm                            Number of groups  =         40

R-squared:                                      Obs per group:
     Within  = 0.3654                                         min =          5
     Between = 0.2375                                         avg =        5.0
     Overall = 0.2954                                         max =          5

                                                F(2,37)           =       5.76
sd(u_i + avg(e_i.)) = .9034525                  Prob > F          =     0.0066

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   1.128085   .3429968     3.29   0.002     .4331071    1.823062
          x2 |  -.2568295   .2873123    -0.89   0.377    -.8389796    .3253206
       _cons |   .8297597   .1453072     5.71   0.000     .5353393     1.12418
------------------------------------------------------------------------------
```

### `PanelRegressFD`

**Stata 指令:** `xtreg ypanel x1 x2, fd`

一阶差分估计量，即 Stata 的 `xtreg, fd`。每期与紧邻的前一期作差（`t` 对 `t - 1`，因此缺失期不会被跨接），模型不含常数项；patsy 隐含的截距在进入后端之前被移除，因为后端拒绝含常数项的一阶差分回归。在 40 个实体、5 期的面板上，可用观测为 160 个，这正是 `e(N)` 报告的数值。

**签名**

```python
ws.PanelRegressFD(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressFD.from_formula`**

```python
PanelRegressFD.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressFE'"
```

**`PanelRegressFD.fit`**

```python
PanelRegressFD.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, *, entity_effects: 'bool' = False, time_effects: 'bool' = False, wls: 'bool' = False, sa: 'bool' = False, cre: 'bool' = False, nomeans: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelRegressFD.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

Group variable: firm                              Number of groups =      40
                                                                Obs per group:
                                                                    min =       5
                                                                    avg =       5
                                                                    max =       5
Log likelihood = -274.0773697                        Prob > chi2      =  0.0000

Number of obs         =        160
F(2, 158)             =      40.91
Prob > F              =     0.0000
R-squared             =     0.3412
Adj R-squared         =     0.3370
Root MSE              =     1.3503

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6218778    .069845     8.90   0.000     .4839276     .759828
          x2 |  -.1015749   .0754635    -1.35   0.180    -.2506223    .0474726
```

**注意:** 公式与所有 patsy 公式一样隐含一个常数项，而该常数项会被静默丢弃：没有保留它的选项，因此 `e(b)` 只含斜率。

### `IV2SLS`

**Stata 指令:** `ivregress 2sls ytreat x1 (treat = x3)`

两阶段最小二乘，即 Stata 的 `ivregress 2sls`。公式采用 linearmodels 的语法 `'ytreat ~ x1 + [treat ~ x3]'`；Stata 的 `(endog = instrument)` 写法会被拒绝，因为该语法交由后端解析，而非重新实现。外生回归元、内生回归元与被排除工具变量分别命名，且 `e(b)` 按 Stata 的顺序报告——内生在前、包含的外生在后、`_cons` 最后——尽管设计矩阵是按相反顺序构建的。

**签名**

```python
ws.IV2SLS(endog: 'Any', exog: 'Any', endog_instr: 'Any', instruments: 'Any', *, param_names: 'Sequence[str] | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None, **kwargs: 'Any') -> 'None'
```

**`IV2SLS.from_formula`**

```python
IV2SLS.from_formula(formula: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> "'IV2SLS'"
```

**`IV2SLS.fit`**

```python
IV2SLS.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.IV2SLS.from_formula('ytreat ~ x1 + [treat ~ x3]', base).fit().summary(style='stata')
```

**输出**

```text

Instrumental-variables 2SLS regression            Number of obs   =        200
                                                  Wald chi2(2)    =     135.14
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.5247
                                                  Root MSE        =     .98083

------------------------------------------------------------------------------
      ytreat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       treat |   1.444141   .2839408     5.09   0.000     .8876271    2.000654
          x1 |   .7721013   .0689206    11.20   0.000     .6370194    .9071831
       _cons |   .9463986   .1952162     4.85   0.000     .5637819    1.329015
------------------------------------------------------------------------------
Endogenous: treat
Exogenous:  x1 x3
```

**注意:** `HC0` 对应 Stata 的 `vce(robust)`，`HC1` 对应 `vce(robust) small`——与 `regress` 相反，那里 `vce(robust)` 就是 HC1。`HC2`/`HC3` 被拒绝，因为 `ivregress` 没有可供复现的杠杆修正稳健 VCE。`e(df_r)` 存的是 `N`：除非给出 `small`，Stata 将其留作缺失，而缺失值无法被存下来。

### `IVLIML`

**Stata 指令:** `ivregress liml ytreat x1 (treat = x3)`

有限信息最大似然，即 Stata 的 `ivregress liml`。以 LIML 的 `kappa` 求解 k 类问题，`kappa` 由 `e(kappa)` 报告。恰好识别时该 `kappa` 为 1，估计值与 2SLS 相同；模型过度识别时 `kappa` 偏离 1，估计值随之不同。两者都在 fixture 数据上实测：恰好识别时 `e(kappa)` 打印 1.0，系数与 `IV2SLS` 一致；加入第二个工具变量后 `kappa` 约为 1.0183，系数明显不同。

**签名**

```python
ws.IVLIML(endog: 'Any', exog: 'Any', endog_instr: 'Any', instruments: 'Any', *, param_names: 'Sequence[str] | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None, **kwargs: 'Any') -> 'None'
```

**`IVLIML.from_formula`**

```python
IVLIML.from_formula(formula: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> "'IV2SLS'"
```

**`IVLIML.fit`**

```python
IVLIML.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.IVLIML.from_formula('ytreat ~ x1 + [treat ~ x3 + x2]', base).fit().summary(style='stata')
```

**输出**

```text

Instrumental-variables LIML regression            Number of obs   =        200
                                                  Wald chi2(2)    =     128.73
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.5189
                                                  Root MSE        =     .98683

------------------------------------------------------------------------------
      ytreat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       treat |   1.290524   .2830631     4.56   0.000     .7357303    1.845317
          x1 |   .7653347    .069321    11.04   0.000      .629468    .9012013
       _cons |   1.045101   .1948412     5.36   0.000     .6632198    1.426983
------------------------------------------------------------------------------
Endogenous: treat
Exogenous:  x1 x3 x2
```

**注意:** `cov_type='HC2'`/`'HC3'` 因与 `IV2SLS` 相同的原因被拒绝：`ivregress` 没有可供复现的杠杆修正稳健 VCE。

### `IVGMM`

**Stata 指令:** `ivregress gmm ytreat x1 (treat = x3)`

广义矩估计，即 Stata 的 `ivregress gmm`。`ivregress gmm` 把*两*件事都系于 `vce()`，而不是一件：`e(b)` 的协方差与 GMM 权重矩阵 `W`，后者来自同一个矩协方差。因此 westata 也依据 `cov_type` 选择后端的权重矩阵。模型恰好识别时，这只会改变标准误；过度识别时*点估计*也会变动，这正是 Stata 的行为，也是那里 GMM 与 2SLS 不同的原因。在 fixture 数据上用两个工具变量实测：恰好识别时 `cov_type='cluster'` 不改变系数；加入第二个工具变量后，聚类使系数变动约 1.1e-2。

**签名**

```python
ws.IVGMM(endog: 'Any', exog: 'Any', endog_instr: 'Any', instruments: 'Any', *, param_names: 'Sequence[str] | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None, **kwargs: 'Any') -> 'None'
```

**`IVGMM.from_formula`**

```python
IVGMM.from_formula(formula: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> "'IV2SLS'"
```

**`IVGMM.fit`**

```python
IVGMM.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Any' = None, ssc: 'Any' = None, **kwargs: 'Any') -> 'StataResults'
```

**示例**

```python
ws.IVGMM.from_formula('ytreat ~ x1 + [treat ~ x3]', base).fit().summary(style='stata')
```

**输出**

```text

Instrumental-variables GMM regression             Number of obs   =        200
                                                  Wald chi2(2)    =     176.20
                                                  Prob > chi2     =     0.0000
                                                  R-squared       =     0.5247
                                                  Root MSE        =     .98083
GMM weight matrix: Robust

------------------------------------------------------------------------------
      ytreat | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       treat |   1.444141   .2801603     5.15   0.000     .8950365    1.993245
          x1 |   .7721013   .0603991    12.78   0.000     .6537212    .8904813
       _cons |   .9463986   .1922365     4.92   0.000     .5696219    1.323175
------------------------------------------------------------------------------
Endogenous: treat
Exogenous:  x1 x3
```

**注意:** 协方差是后端的 GMM 权重矩阵三明治，无法经由面向 OLS 的 `vce.compute_cov` 路径表达，因此 `cov_kwds` 原样转发给后端，而不是在此处解释。

### `PanelIVRegress`

**Stata 指令:** `xtivreg ypanel x1 (x2 = x3), fe`

面板工具变量，即 Stata 的 `xtivreg`，`method='fe'`（组内 2SLS）或 `method='re'`（G2SLS）。公式采用 Stata 写法 `'ypanel ~ x1 + (x2 = x3)'`，括号内的工具变量区块被文本拆出，使各部分内部的因子展开与交互项照常工作。对 `fe`，组内变换施于因变量、外生回归元、内生回归元*以及工具变量*——未去均值的工具变量仍携带实体效应，投影会把它本应移除的固定效应重新吸收一部分。常数项随后由实体均值反解得到。

**签名**

```python
ws.PanelIVRegress(endog: 'Any', exog: 'Any', endog_regressors: 'Any', instruments: 'Any', *, exog_names: 'Sequence[str]', endog_names: 'Sequence[str]', instrument_names: 'Sequence[str]', codes: 'np.ndarray', sizes: 'np.ndarray', method: 'str' = 'fe', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`PanelIVRegress.from_formula`**

```python
PanelIVRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, method: 'str' = 're', subset: 'Any' = None) -> "'PanelIVRegress'"
```

**`PanelIVRegress.fit`**

```python
PanelIVRegress.fit(self, cov_type: 'str' = 'nonrobust', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 100, strict: 'bool' = False, first: 'bool' = False, small: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelIVRegress.from_formula('ypanel ~ x1 + (x2 = x3)', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

G2SLS random-effects IV regression              Number of obs     =        200
Group variable: firm                            Number of groups  =         40

R-squared:                                      Obs per group:
     Within  = 0.2397                                         min =          5
     Between = 0.1509                                         avg =        5.0
     Overall = 0.1956                                         max =          5

                                                Wald chi2(2)      =      63.75
corr(u_i, X) = 0 (assumed)                      Prob > chi2       =     0.0000

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7652087   .0977032     7.83   0.000      .573714    .9567034
          x2 |  -.8157812   3.817934    -0.21   0.831    -8.298793    6.667231
       _cons |   .8860828   .2657527     3.33   0.001     .3652171    1.406948
-------------+----------------------------------------------------------------
     sigma_u |  .75517507
     sigma_e |  1.1961772
         rho |  .28498377   (fraction of variance due to u_i)
------------------------------------------------------------------------------
```

**注意:** 只实现了 `fe` 与 `re`。Stata 的 `be`、`fd` 以及 Baltagi 的 `ec2sls` 会抛 `UnsupportedError`，而不是退回到某个相近的估计量，因为差别在变换本身，不在显示。

### `PanelGls`

**Stata 指令:** `xtgls y x1 x2, panels(heteroskedastic)`

面板 GLS，即 Stata 的 `xtgls`。`panels` 接受 `iid`、`heteroskedastic`（默认）与 `correlated`；`corr` 接受 `independent`（默认）与 `ar1`，后者以各面板共用的一个自相关系数做 Prais-Winsten 变换，再做同样的 GLS 步。这是两步可行 GLS，不是混合 OLS：各面板自身的方差为各自面板加权，因此当这些方差与回归元相关时系数会变动。在 fixture 数据上实测，`panels(heteroskedastic)` 给出 `x1 = .8398055`，而同一数据的 `Regress` 给出 `.8406445`。

**签名**

```python
ws.PanelGls(endog: 'Any', exog: 'Any', codes: 'np.ndarray', sizes: 'np.ndarray', *, param_names: 'Sequence[str]', panels: 'str' = 'iid', corr: 'str' = 'independent', nmk: 'bool' = False, rhotype: 'str' = 'regress', force: 'bool' = False, weights: 'Any' = None, weight_type: 'str | None' = None, model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`PanelGls.from_formula`**

```python
PanelGls.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, panels: 'str' = 'iid', corr: 'str' = 'independent', nmk: 'bool' = False, rhotype: 'str' = 'regress', force: 'bool' = False, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelGls'"
```

**`PanelGls.fit`**

```python
PanelGls.fit(self, cov_type: 'str' = 'nonrobust', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 100, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelGls.from_formula('y ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text
Cross-sectional time-series FGLS regression

Coefficients:  generalized least squares
Panels:        iid
Correlation:   no autocorrelation

Estimated covariances      =         1          Number of obs     =        200
Estimated autocorrelations =         0          Number of groups  =         40
Estimated coefficients     =         3          Time periods      =          5
                                                Wald chi2(2)      =     184.77
                                                Prob > chi2       =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8406445   .0719255    11.69   0.000     .6996732    .9816159
          x2 |   -.512087    .074259    -6.90   0.000     -.657632    -.366542
       _cons |   1.005003   .0738682    13.61   0.000     .8602236    1.149781
```

**注意:** `panels(iid) corr(independent) nmk` 是能复现 `regress` 的组合，因为那里唯一缺少的就是 `nmk` 补上的 `N/(N-k)` 因子。`corr(psar1)`（每个面板单独一个系数）以及 robust/cluster 协方差会直接抛错，而不是把共用 rho 或常规数字挂在错误的标签下一并返回。模块文档字符串提到 `igls`，但 `fit` 并没有该参数，所以传入它会以 `TypeError` 失败，而不会抛 westata 的错误。

### `PanelPcse`

**Stata 指令:** `xtpcse y x1 x2, corr(independent)`

面板校正标准误，即 Stata 的 `xtpcse`（Beck-Katz）。点估计为 OLS，协方差为面板校正 VCE 且不施加小样本因子；`selection` 为 `casewise`（Stata 默认，用所有面板共有的期估计扰动协方差）或 `pairwise`（用每一对面板共有的期）。汇总打印面板设计区块——panels、估计的协方差数、自相关数与系数数——并报告 Wald 卡方而非 F。

**签名**

```python
ws.PanelPcse(endog: 'Any', exog: 'Any', codes: 'np.ndarray', sizes: 'np.ndarray', *, param_names: 'Sequence[str]', correlation: 'str' = 'independent', assumption: 'str' = 'pcse', rhotype: 'str' = 'regress', np1: 'bool' = False, nmk: 'bool' = False, selection: 'str' = 'casewise', periods: 'np.ndarray | None' = None, model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelPcse.from_formula`**

```python
PanelPcse.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, correlation: 'str' = 'independent', assumption: 'str' = 'pcse', rhotype: 'str' = 'regress', np1: 'bool' = False, nmk: 'bool' = False, selection: 'str' = 'casewise', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelPcse'"
```

**`PanelPcse.fit`**

```python
PanelPcse.fit(self, cov_type: 'str' = 'pcse', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 100, strict: 'bool' = False, detail: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelPcse.from_formula('y ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text
Linear regression, correlated panels corrected standard errors (PCSEs)

Group variable:   firm                          Number of obs     =        200
Time variable:    year                          Number of groups  =         40
Panels:           correlated (balanced)         Obs per group:
Autocorrelation:  no autocorrelation                          min =          5
                                                              avg =          5
                                                              max =          5
Estimated covariances      =       820          R-squared         =     0.4802
Estimated autocorrelations =         0          Wald chi2(2)      =     195.35
Estimated coefficients     =         3          Prob > chi2       =     0.0000

------------------------------------------------------------------------------
             |           Panel-corrected
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8406445   .0649097    12.95   0.000     .7134238    .9678653
          x2 |   -.512087   .0873288    -5.86   0.000    -.6832483   -.3409257
       _cons |   1.005003    .107612     9.34   0.000     .7940868    1.215918
```

**注意:** 在平衡面板上 `time=` 可以省略，此时期数按行序位置读取。在非平衡面板上则必须给出：否则抛 `ConsistencyError` 并点明该参数，因为按位置配对行所算出的量并不是协方差。`correlation='ar1'`/`'psar1'` 会用 Prais-Winsten 取代 OLS，一律抛 `UnsupportedError`。

### `PanelAbond`

**Stata 指令:** `xtabond ypanel x1, lags(1)`

Arellano-Bond / Blundell-Bond 动态面板 GMM，即 Stata 的 `xtabond` 家族。在一阶差分方程上做一步 GMM；`lags` 决定因变量的多少个滞后进入回归，`cov_type` 为 `'gmm'`（默认）或 `'robust'`。只支持平衡面板。工具变量个数以两种方式报告：`e(instruments)`/`e(zrank)` 是 Stata 的「Number of instruments」（比差分侧列数多一，因为 Stata 还声明了差分估计量用不到的水平方程矩），而 `e(instruments_difference)` 是实际使用的列数。

**签名**

```python
ws.PanelAbond(endog: 'Any', exog: 'Any', groups: 'Any', periods: 'Any', *, lags: 'int' = 1, param_names: 'Sequence[str] | None' = None, exog_names: 'Sequence[str] | None' = None, system: 'bool' = False, model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`PanelAbond.from_formula`**

```python
PanelAbond.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', lags: 'int' = 1, system: 'bool' = False, subset: 'Any' = None) -> "'PanelAbond'"
```

**`PanelAbond.fit`**

```python
PanelAbond.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 100, strict: 'bool' = False, twostep: 'bool' = False, noconstant: 'bool' = False, maxldep: 'int | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelAbond.from_formula('ypanel ~ x1', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text
Arellano–Bond dynamic panel-data estimation     Number of obs    =     120
Group variable: firm                            Number of groups =      40
Time variable: year
                                                   Obs per group:
                                                           min =       3
                                                           avg =     3.0
                                                           max =       3
Number of instruments =      8                  Wald chi2(2)     =   30.43
                                                Prob > chi2      =  0.0000
One-step results


------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
        L1.y |   .2296989   .1226223     1.87   0.061    -.0106364    .4700341
          x1 |   .6069829   .1107299     5.48   0.000     .3899563    .8240095
```

**注意:** Sargan、Hansen、AR(1) 与 AR(2) 干脆不报告，而不是近似报告：手册并未完整给出它们的精确构造，而一个错误的过度识别统计量比它的缺席更像权威结论。`system=True` 只是把结果标记为系统 GMM——水平方程的矩并未估计，系数仍是差分估计量的。

### `ErrorsInVariablesRegress`

**Stata 指令:** `eivreg y x1 x2, reliab(x1 .9)`

含测量误差的回归，即 Stata 的 `eivreg`。`reliab` 是必填项，把回归元名字映射到假定的信度；缺少它会直接报错，因为未修正的衰减不过是换了个名字的 OLS。估计量从归一化交叉积中减去测量误差方差（`A = X'X/n - S`），这是消去衰减而不是重新加权；标准误来自 M 估计三明治，其中包含 `S` 对系数的导数——丢掉这一项会使标准误出错，尽管系数不变。

**签名**

```python
ws.ErrorsInVariablesRegress(endog: 'Any', exog: 'Any', reliab: 'Mapping[str, float]', *, param_names: 'Sequence[str]', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`ErrorsInVariablesRegress.from_formula`**

```python
ErrorsInVariablesRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, reliab: 'Mapping[str, float] | None' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'ErrorsInVariablesRegress'"
```

**`ErrorsInVariablesRegress.fit`**

```python
ErrorsInVariablesRegress.fit(self, cov_type: 'str | None' = 'nonrobust', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, eform: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.ErrorsInVariablesRegress.from_formula('y ~ x1 + x2', base, reliab={'x1': 0.9}).fit().summary(style='stata')
```

**输出**

```text
Errors-in-variables regression


     Assumed
----------------------------                    Number of obs     =        200
                                                F(2, 197)         =      97.02
                                                Prob > F          =     0.0000

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .934051    .078524    11.90   0.000     .7791954    1.088907
          x2 |  -.5117214   .0713415    -7.17   0.000    -.6524125   -.3710303
       _cons |   .9996233   .0743546    13.44   0.000     .8529901    1.146257
```

**注意:** 只提供未调整的 VCE：`cov_type='robust'` 会抛 `UnsupportedError`。若 `reliab` 中给出的名字不是回归元，同样会报错，且消息会列出它实际找到的回归元。

### `SeeminglyUnrelatedRegress`

**Stata 指令:** `sureg (y1 x1) (y2 x2)`

似不相关回归，即 Stata 的 `sureg`。它接受一个双端公式的*序列*：`from_formula(['y1 ~ x1', 'y2 ~ x2'], data)`，而不是单个字符串。系数带方程标签前缀（`y1:x1`、`y2:_cons`），否则堆叠后的系数向量会含重复名字。跨方程协方差为 `Sigma_ij = e_i'e_j / n`——标准误取决于除数 `n` 而非 `n - k`——方程组按块求解，而不是把完整的 Kronecker 矩阵显式展开。

**签名**

```python
ws.SeeminglyUnrelatedRegress(designs: 'Sequence[np.ndarray]', responses: 'Sequence[np.ndarray]', *, equation_names: 'Sequence[str]', param_names: 'Sequence[Sequence[str]]', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`SeeminglyUnrelatedRegress.from_formula`**

```python
SeeminglyUnrelatedRegress.from_formula(equations: 'Sequence[str]', data: 'pd.DataFrame', *, names: 'Sequence[str] | None' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'SeeminglyUnrelatedRegress'"
```

**`SeeminglyUnrelatedRegress.fit`**

```python
SeeminglyUnrelatedRegress.fit(self, cov_type: 'str | None' = 'nonrobust', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, iterate: 'bool' = False, constraints: 'Any' = None, level: 'float | None' = None, dfk: 'bool' = False, dfk2: 'bool' = False) -> 'StataResults'
```

**示例**

```python
ws.SeeminglyUnrelatedRegress.from_formula(['y1 ~ x1', 'y2 ~ x2'], base).fit().summary(style='stata')
```

**输出**

```text
Seemingly unrelated regression
------------------------------------------------------------------------------
Equation             Obs   Params         RMSE  "R-squared"      chi2   P>chi2
------------------------------------------------------------------------------
y1                   200        1    1.0169773      0.2718      73.77   0.0000
y2                   200        1     .9704172      0.1092      24.73   0.0000
------------------------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          x1 |   .6028085   .0701866     8.59   0.000     .4652454    .7403717
       _cons |   .9131627    .072023    12.68   0.000     .7720002    1.054325
-------------+----------------------------------------------------------------
y2           |
          x2 |  -.3438779   .0691467    -4.97   0.000    -.4794029   -.2083529
       _cons |   1.958213   .0687593    28.48   0.000     1.823447    2.092978
```

**注意:** `iterate=True`（Stata 的 `isure`）被拒绝，因为其收敛规则未被精确文档化，而错误的规则会改变最后一次迭代后的每一个标准误。`cov_type='robust'` 走 `reg3` 的稳健三明治，确实会改变所报告的标准误，但 `e(vce)` 仍读作 `'unadjusted'`——若要知道拿到的是哪种 VCE，请读结果对象的 `cov_type` 属性。`cov_type='cluster'` 被拒绝；所有方程必须使用相同的观测，样本不一致会报错，而不是在各样本不等的条件下强行拟合。

### `MultivariateRegress`

**Stata 指令:** `mvreg y1 y2 = x1 x2`

多元回归，即 Stata 的 `mvreg`，写作 `'y1 y2 = x1 x2'`，结果变量在 `=` 左侧，共用的回归元列表在右侧。每个方程都使用全部回归元，因此系数就是逐方程的 OLS；只有 VCE 用到跨方程残差协方差 `V = Sigma (x) (X'X)^-1`，其中 `Sigma_ij = u_i'u_j / (n - k)`。注意这里的除数是 `n - k`，而 `sureg` 用 `n`：当各方程含不同回归元时，两个命令在同一数据上因此结果不同，这是设定差异，不是不一致。

**签名**

```python
ws.MultivariateRegress(designs: 'Sequence[np.ndarray]', responses: 'Sequence[np.ndarray]', *, outcome_names: 'Sequence[str]', param_names: 'Sequence[str]', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`MultivariateRegress.from_formula`**

```python
MultivariateRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, noconstant: 'bool' = False) -> "'MultivariateRegress'"
```

**`MultivariateRegress.fit`**

```python
MultivariateRegress.fit(self, cov_type: 'str | None' = 'nonrobust', cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.MultivariateRegress.from_formula('y1 y2 = x1 x2', base).fit().summary(style='stata')
```

**输出**

```text
Equation             Obs   Parms        RMSE    "R-sq"          F      P>F
--------------------------------------------------------------------------
y1                   200       3   1.0243928    0.2722    36.8382   0.0000
y2                   200       3    .9740065    0.1160    12.9271   0.0000
--------------------------------------------------------------------------

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
y1           |
          x1 |   .6070447   .0707867     8.58   0.000     .4674478    .7466416
          x2 |  -.0243666   .0730832    -0.33   0.739    -.1684925    .1197593
       _cons |    .914468   .0726986    12.58   0.000     .7711007    1.057835
-------------+----------------------------------------------------------------
y2           |
          x1 |  -.0832083   .0673049    -1.24   0.218    -.2159389    .0495224
          x2 |  -.3430494   .0694885    -4.94   0.000    -.4800863   -.2060126
       _cons |   1.962931   .0691228    28.40   0.000     1.826615    2.099247
```

**注意:** 只实现了未调整的 VCE；`cov_type='robust'` 会抛 `UnsupportedError`，因为该命令只有未调整 VCE 经过与 Stata 的验证。

### `RobustRegress`

**Stata 指令:** `rreg y x1 x2`

稳健回归，即 Stata 的 `rreg`，按 Stata 的语句顺序执行：先拟合 OLS，剔除 Cook's D 大于 1 的观测后重拟合，迭代 Huber 权重，再迭代双权重，最后对调整后的响应变量做一次无权回归。`tune`（默认 7）缩放双权重常数 `c_b = 4.685 * tune / 7`，`tolerance` 默认为 0.01——即 Stata 自身的停止规则。该默认值有实质影响：迭代更紧会落到另一个点上，所以 `tolerance=1e-9` 得到的是完全收敛的估计，而非 Stata 的估计。

**签名**

```python
ws.RobustRegress(endog: 'Any', exog: 'Any', *, tune: 'float' = 7.0, param_names: 'list[str] | None' = None) -> 'None'
```

**`RobustRegress.from_formula`**

```python
RobustRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, tune: 'float' = 7.0, subset: 'Any' = None) -> "'RobustRegress'"
```

**`RobustRegress.fit`**

```python
RobustRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 1000, tolerance: 'float' = 0.01, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.RobustRegress.from_formula('y ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text
Robust regression

Robust regression                               Number of obs     =        200
                                                F(  2,       197) =      81.25
                                                Prob > F          =     0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8381007   .0763045    10.98   0.000     .6876222    .9885792
          x2 |  -.5063725   .0787801    -6.43   0.000    -.6617331   -.3510119
       _cons |   1.019782   .0783655    13.01   0.000     .8652395    1.174325
```

**注意:** 报告的 `mss`/`rss`/`mse`/`rmse`/`r2`/`F` 描述的是对调整后响应变量的无权回归——也就是 Stata 真正发布的那个回归——而不是由最终双权重构造的加权平方和，后者是另一个量。

### `QuantileRegress`

**Stata 指令:** `qreg y x1 x2, quantile(.5)`

分位数回归，即 Stata 的 `qreg`。在 `quantile` 处最小化检验函数，用 IRLS 求解；由于目标函数是分段线性的，可能有多个参数向量达到同一最小值，求解器返回其中之一。标准误使用 Stata 的 `fitted` 稀疏度估计量——在 `quantile ± h` 处以 Hall-Sheather 带宽重新拟合回归——而不是对残差做核密度估计；后者会改变每一个标准误，却不动系数。两个报告细节容易误读：`e(sum_adev)`/`e(sum_rdev)` 是检验函数之和，而非绝对值之和；`e(q_v)`（打印为「(about q)」）是结果变量的第 `ceil(n*tau)` 个次序统计量，而不是插值分位数。

**签名**

```python
ws.QuantileRegress(endog: 'Any', exog: 'Any', *, quantile: 'float' = 0.5, param_names: 'list[str] | None' = None) -> 'None'
```

**`QuantileRegress.from_formula`**

```python
QuantileRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, quantile: 'float' = 0.5, subset: 'Any' = None, weights: 'str | None' = None, weight_type: 'str | None' = None) -> "'QuantileRegress'"
```

**`QuantileRegress.fit`**

```python
QuantileRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 2000, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.QuantileRegress.from_formula('y ~ x1 + x2', base, quantile=0.5).fit().summary(style='stata')
```

**输出**

```text

Median regression                                   Number of obs =        200
  Raw sum of deviations 112.7471 (about 1.0899456)
  Min sum of deviations   84.134                    Pseudo R2     =     0.2538

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8769292   .0996525     8.80   0.000     .6804067    1.073452
          x2 |  -.4154447   .1028856    -4.04   0.000    -.6183432   -.2125463
       _cons |   1.082302    .102344    10.58   0.000     .8804712    1.284132
```

**注意:** `e(marginsnotok)` 为 `"stdp stddp residuals"`，因此 `predict` 只提供 `xb`、`stdp` 与 `residuals`；`stddp` 是仅限 `sqreg` 的类型，在 `qreg` 之后调用会报错。

### `BootstrappedQuantileRegress`

**Stata 指令:** `bsqreg y x1 x2, quantile(.5)`

自助法分位数回归，即 Stata 的 `bsqreg`。点估计就是普通的 `qreg` 估计，只有标准误来自自助法（对行重抽样并重拟合）。`reps` 默认为 200，`seed` 使抽样可复现；不给 seed 时会从系统熵中新抽一个种子，对应 Stata 使用会话当前的 `c(seed)` 而非固定常数——但抽到的值不会存到结果里，因此未给种子的拟合事后无法复现。结构上它就是单分位数的 `SimultaneousQuantileRegress`，这正是 `[R] qreg` 所述的等价关系，因此两者在重抽样方案上不可能不一致。

**签名**

```python
ws.BootstrappedQuantileRegress(endog: 'Any', exog: 'Any', *, quantile: 'float' = 0.5, param_names: 'list[str] | None' = None) -> 'None'
```

**`BootstrappedQuantileRegress.from_formula`**

```python
BootstrappedQuantileRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, quantile: 'float' = 0.5, subset: 'Any' = None) -> "'BootstrappedQuantileRegress'"
```

**`BootstrappedQuantileRegress.fit`**

```python
BootstrappedQuantileRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, reps: 'int' = 200, seed: 'int | None' = None, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.BootstrappedQuantileRegress.from_formula('y ~ x1 + x2', base, quantile=0.5).fit(reps=50, seed=20261031).summary(style='stata')
```

**输出**

```text

Median regression, bootstrap(50) SEs                Number of obs =         200
  bootstrap(50) SEs                                   .5 Pseudo R2=      0.2538
              |               Bootstrap

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8769292   .1121582     7.82   0.000     .6557443    1.098114
          x2 |  -.4154447   .1100326    -3.78   0.000    -.6324376   -.1984518
       _cons |   1.082302    .121178     8.93   0.000     .8433292    1.321274
```

**注意:** bootstrap 种子记录在 `e(seed)` 中，因此**即使未指定种子**也可复现：把 `seed=result.e['seed']` 传回 `fit()`，各次重抽样会完全重复。Stata 通过 `c(seed)` 与 `set seed` 提供同样的保证。另外，行序在重抽样之间会延续（与 Stata 的 `bsampl_w`/`qreg_c` 循环一致），因此每次重抽样并非从原始数据顺序开始。

### `SimultaneousQuantileRegress`

**Stata 指令:** `sqreg y x1 x2, quantiles(.25 .5 .75)`

联合分位数回归，即 Stata 的 `sqreg`。一次拟合多个分位数，并对整个参数向量做自助法：每个重复抽一组样本，在该样本上拟合全部分位数，这正是协方差「联合」的含义——跨分位区块度量的是各分位数在同一次重抽样下如何一起变动，而独立抽样会破坏这一点。参数名带分位数前缀（`q0.25:x1`）。`predict(kind='stddp')` 给出前两个分位数线性预测之差的标差误，使用跨方程协方差，而不是把两个方差相加。

**签名**

```python
ws.SimultaneousQuantileRegress(endog: 'Any', exog: 'Any', *, quantiles: 'Sequence[float]' = (0.25, 0.5, 0.75), param_names: 'list[str] | None' = None) -> 'None'
```

**`SimultaneousQuantileRegress.from_formula`**

```python
SimultaneousQuantileRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, quantiles: 'Sequence[float]' = (0.25, 0.5, 0.75), subset: 'Any' = None) -> "'SimultaneousQuantileRegress'"
```

**`SimultaneousQuantileRegress.fit`**

```python
SimultaneousQuantileRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, reps: 'int' = 200, seed: 'int | None' = None, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.SimultaneousQuantileRegress.from_formula('y ~ x1 + x2', base, quantiles=(0.25, 0.75)).fit(reps=50, seed=20261031).summary(style='stata')
```

**输出**

```text

Simultaneous quantile regression                    Number of obs =         200
  bootstrap(50) SEs                                  .25 Pseudo R2=      0.2766
                                                     .75 Pseudo R2=      0.2865
              |               Bootstrap

---------------------------------------------------------------------------------
                | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
----------------+----------------------------------------------------------------
q25             |
          _cons |   .2844253   .1424902     2.00   0.047     .0034234    .5654271
             x1 |   .8812208   .0912798     9.65   0.000     .7012098    1.061232
             x2 |  -.5777819   .0855812    -6.75   0.000    -.7465548   -.4090089
----------------+----------------------------------------------------------------
q75             |
          _cons |   1.687185   .0816591    20.66   0.000     1.526147    1.848224
             x1 |   .8443399   .0971126     8.69   0.000     .6528262    1.035854
             x2 |  -.4856428   .0760268    -6.39   0.000    -.6355736    -.335712
```

**注意:** `stddp` 需要至少两个分位数、且两个方程使用相同回归元的 `sqreg` 结果，否则会报错。默认 `reps=200` 使三分位数的拟合在 200 行数据上耗时约二十秒，因此上例传入了更小的 `reps`，并只取两个分位数。 种子记录在 `e(seed)` 中，把该值传回 `fit(seed=...)` 即可复现未指定种子的拟合。

### `NeweyWestResults`

**Stata 指令:** `newey y x1 x2, lag(2)`

`newey_west` 返回的对象：`regress` 的点估计套在 `newey_west` 更窄的结果表面之下。调用方会看到与普通 `StataResults` 的两处差别。`e()` 只含 `newey_west` 自身的标量与宏，因为 `newey_west` 发布的是全新的 `e()` 而非扩展 `regress` 的，所以 `r2`、`r2_a`、`rmse`、`sigma`、`rss`、`mss`、`ll` 都不存在。并且 `predict` 只接受 `xb`、`index`、`stdp` 与 `residuals`。直接构造它需要已拟合的结果与 `lag`；通常由 `ws.Newey.from_formula(formula, data, lag=...).fit()` 返回。

**签名**

```python
ws.NeweyWestResults(results: 'Any', *, lag: 'int') -> 'None'
```

**示例**

```python
ws.Newey.from_formula('y ~ x1 + x2', base, lag=2).fit().summary(style='stata')
```

**输出**

```text

Regression with Newey–West standard errors      Number of obs     =        200
Maximum lag = 2                                 F(  2,       197) =     107.69
                                                Prob > F          =     0.0000

------------------------------------------------------------------------------
             |             Newey–West
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8406445   .0662943    12.68   0.000     .7099069    .9713822
          x2 |   -.512087   .0707643    -7.24   0.000    -.6516398   -.3725342
       _cons |   1.005003   .0768392    13.08   0.000     .8534696    1.156535
```

**注意:** 请求其他任何预测类型都会抛错，并在消息中引述 `newey_p.ado` 的限制，而不是静默转发 `regress` 的十五种类型。

### `Nl`

**Stata 指令:** `nl y = {b0} * exp({b1} * x1)`

非线性最小二乘，即 Stata 的 `nl`。公式采用 Stata 的 `y = <表达式>` 形式，参数置于花括号中，例如 `'y = {b0} + {b1} * x1'`；系数表按 Stata 的 `/` 前缀显示它们（`/b0`）。初值来自 `start=` 或内联写法 `{b0=4}`；两者都没给时，用粗略的乘法网格搜索为优化器提供初值——这很重要，因为若某个参数的量级远离 1，否则根本无法到达。`has_constant` 由参数在表达式中的位置推断，决定总平方和是否中心化以及是否少算一个模型自由度。

**签名**

```python
ws.Nl(endog: 'Any', frame: 'pd.DataFrame', parameter_names: 'Sequence[str]', predictor: 'Callable[[Mapping[str, float], pd.DataFrame], np.ndarray]', *, has_constant: 'bool' = False, start: 'Mapping[str, float] | None' = None, formula: 'str' = '', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`Nl.from_formula`**

```python
Nl.from_formula(formula: 'str', data: 'pd.DataFrame', *, start: 'Mapping[str, float] | None' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, define: "'dict[str, str] | None'" = None) -> "'Nl'"
```

**`Nl.fit`**

```python
Nl.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 200, strict: 'bool' = True, constraints: 'Any' = None, hasconstant: 'str | None' = None, noconstant: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Nl.from_formula('y = {b0} + {b1} * x1', base).fit().summary(style='stata')
```

**输出**

```text

      Source |      SS            df       MS
-------------+----------------------------------   Number of obs   =       200
       Model |  148.66262         1  148.662619    F(1, 198)       =    109.75
    Residual |  268.20453       198  1.35456832    Prob > F        =    0.0000
-------------+----------------------------------   R-squared       =    0.3566
       Total |  416.86715       199  2.09480978    Adj R-squared   =    0.3534
                                                   Res. dev.       =    626.26

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         /b0 |   .9723568   .0824264    11.80   0.000     .8098105    1.134903
         /b1 |    .842525   .0804234    10.48   0.000     .6839286    1.001121
```

**注意:** `fit(strict=True)` 是默认值；优化器不收敛时它会抛 `ConvergenceError`，而不是返回未收敛的结果。该类不保留回归矩阵（`design_matrix` 为 `None`），且 `predict` 没有为 `nl` 注册任何类型，因此即使显式传入 `exog=` 也无法经由它做预测。


## 离散选择、计数与受限因变量

### `Logit`

**Stata 指令:** `logit yb x1 x2`

极大似然逻辑回归，即 Stata 的 `logit`。表头给出 LR 卡方模型检验、仅含常数项的对数似然与伪 R²，随后是对数几率尺度上的系数与 z 值。`e(aic)` 会被存下，且等于 `-2*e(ll) + 2*e(rank)`，与 `estat_ic` 打印的一致。`predict` 接受 `kind='xb'`、`'stdp'`、`'pr'`、`'residuals'` 与 `'score'`。

**签名**

```python
ws.Logit(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`Logit.from_formula`**

```python
Logit.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`Logit.fit`**

```python
Logit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, level: 'float | None' = None, constraints: 'Any' = None, eform: 'bool' = False, nolrtest: 'bool' = False) -> 'StataResults'
```

**示例**

```python
ws.Logit.from_formula('yb ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

Iteration 0:  Log likelihood = -137.98875  

Logistic regression                                     Number of obs =    200
                                                        LR chi2(2)    =  13.90
                                                        Prob > chi2   = 0.0010
Log likelihood = -131.03744                             Pseudo R2     = 0.0504

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5292965   .1527099     3.47   0.001     .2299905    .8286024
          x2 |  -.1323303   .1488764    -0.89   0.374    -.4241227    .1594621
       _cons |   .1522173   .1474054     1.03   0.302    -.1366919    .4411265
------------------------------------------------------------------------------
```

**注意:** 预测类型写作单数 `score`，即方程级得分；复数 `scores` 在 Stata 中专用于多方程模型，因此 `predict(kind='scores')` 会报错而不是返回一列。频数权重经 `from_formula(..., freq_weights='w')` 支持，按行展开实现，这正是 Stata 此处 `fweight` 的含义。

### `Probit`

**Stata 指令:** `probit yb x1 x2`

极大似然 probit 回归，即 Stata 的 `probit`。表头区块与推断表的结构与 `Logit` 相同，但连接函数是标准正态分布函数，因此系数以潜在变量的标准差为单位，在同一数据上小于 logit 的系数。`predict` 提供 `'xb'`、`'stdp'`、`'pr'`、`'residuals'` 与 `'score'`。

**签名**

```python
ws.Probit(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`Probit.from_formula`**

```python
Probit.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`Probit.fit`**

```python
Probit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, level: 'float | None' = None, constraints: 'Any' = None, eform: 'bool' = False, nolrtest: 'bool' = False) -> 'StataResults'
```

**示例**

```python
ws.Probit.from_formula('yb ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

Iteration 0:  Log likelihood = -137.98875  

Probit regression                                       Number of obs =    200
                                                        LR chi2(2)    =  13.97
                                                        Prob > chi2   = 0.0009
Log likelihood = -131.00316                             Pseudo R2     = 0.0506

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3293536   .0928298     3.55   0.000     .1474106    .5112966
          x2 |  -.0799735   .0916574    -0.87   0.383    -.2596188    .0996717
       _cons |   .0947076   .0908939     1.04   0.297    -.0834411    .2728564
------------------------------------------------------------------------------
```

**注意:** 与 `logit` 一样，得分类型写作单数 `score`；复数拼法是 Stata 的多方程形式，会被拒绝。与 `logit` 相同，频数权重按行展开实现。

### `OrderedLogit`

**Stata 指令:** `ologit yord x1 x2`

有序逻辑回归，即 Stata 的 `ologit`。有序结果的不同取值即类别（`e(k_cat)` 为其个数），表中给出斜率以及 `e(k_cat) - 1` 个切点，标记为 `/cut1`、`/cut2` 等，与 Stata 打印的标签一致。`predict(kind='pr')` 返回某一类别的概率；用 `outcome=` 指定是哪一类（默认为第一类），各概率之和为一。

**签名**

```python
ws.OrderedLogit(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`OrderedLogit.from_formula`**

```python
OrderedLogit.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None) -> "'_DiscreteT'"
```

**`OrderedLogit.fit`**

```python
OrderedLogit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, or_: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(yord=base.ycnt.clip(0, 2))
ws.OrderedLogit.from_formula('yord ~ x1 + x2', d).fit().summary(style='stata')
```

**输出**

```text

Ordered logistic regression                             Number of obs =    200
                                                        LR chi2(2)    =  24.81
                                                        Prob > chi2   = 0.0000
Log likelihood = -202.12949                             Pseudo R2     = 0.0578

------------------------------------------------------------------------------
        yord | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6788396   .1431435     4.74   0.000     .3982834    .9593957
          x2 |  -.0554988   .1342388    -0.41   0.679     -.318602    .2076043
-------------+----------------------------------------------------------------
       /cut1 |  -1.147585   .1700937                     -1.480962    -.814207
       /cut2 |   .2706843   .1493337                     -.0220043     .563373
------------------------------------------------------------------------------
```

**注意:** 模型假定结果是有序类别：若传入连续变量，每个不同取值都会成为一个类别，于是在连续响应上 `e(k_cat)` 等于样本量，并会与斜率一同估计 `k_cat - 1` 个切点。`predict` 不提供 `'score'` 类型——只有 `'xb'`、`'stdp'`、`'pr'` 和 `'residuals'`——因为得分会是每个方程一列。

### `OrderedProbit`

**Stata 指令:** `oprobit yord x1 x2`

有序 probit 回归，即 Stata 的 `oprobit`。它与 `OrderedLogit` 使用同一套有序类别机制，只是以正态分布代替逻辑分布，因此同样给出斜率与 `e(k_cat) - 1` 个切点；在同一数据上，LR 检验与对数似然处于可比量级，但系数系统性地更小（逻辑尺度相对正态尺度约需乘 1.6）。`predict(kind='pr')` 接受同样的可选参数 `outcome=`。

**签名**

```python
ws.OrderedProbit(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`OrderedProbit.from_formula`**

```python
OrderedProbit.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None) -> "'_DiscreteT'"
```

**`OrderedProbit.fit`**

```python
OrderedProbit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, or_: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(yord=base.ycnt.clip(0, 2))
ws.OrderedProbit.from_formula('yord ~ x1 + x2', d).fit().summary(style='stata')
```

**输出**

```text

Ordered probit regression                               Number of obs =    200
                                                        LR chi2(2)    =  24.01
                                                        Prob > chi2   = 0.0000
Log likelihood = -202.52596                             Pseudo R2     = 0.0560

------------------------------------------------------------------------------
        yord | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4063142   .0853207     4.76   0.000     .2390887    .5735398
          x2 |  -.0356842   .0825221    -0.43   0.665    -.1974245     .126056
-------------+----------------------------------------------------------------
       /cut1 |  -.6815503   .0986671                     -.8749343   -.4881663
       /cut2 |   .1743743   .0919787                     -.0059006    .3546491
------------------------------------------------------------------------------
```

**注意:** 只有离散结果才有意义：连续列会每个不同取值生成一个类别和 `k_cat - 1` 个切点，这样的模型不可识别。未注册 `'score'` 预测类型；可用类型为 `'xb'`、`'stdp'`、`'pr'` 与 `'residuals'`。

### `Poisson`

**Stata 指令:** `poisson ycnt x1 x2`

极大似然 Poisson 回归，即 Stata 的 `poisson`。系数在对数均值尺度上；表头打印 LR 卡方检验、`e(ll_0)` 与伪 R²。`predict(kind='n')` 与 `kind='ir'` 都给出预测均值（在本数据上数值完全相同），而 `kind='pr'` 需要指定计数：`predict(kind='pr', n=2)` 给出 `Pr(y = 2)`；不指定就调用 `'pr'` 会报错，而不是擅自假定一个取值。

**签名**

```python
ws.Poisson(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`Poisson.from_formula`**

```python
Poisson.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`Poisson.fit`**

```python
Poisson.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, level: 'float | None' = None, constraints: 'Any' = None, eform: 'bool' = False, nolrtest: 'bool' = False) -> 'StataResults'
```

**示例**

```python
ws.Poisson.from_formula('ycnt ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

Poisson regression                                      Number of obs =    200
                                                        LR chi2(2)    =  35.40
                                                        Prob > chi2   = 0.0000
Log likelihood = -299.6568                              Pseudo R2     = 0.0558

------------------------------------------------------------------------------
        ycnt | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3319199    .055595     5.97   0.000     .2229556    .4408841
          x2 |   .0025616   .0575378     0.04   0.964    -.1102105    .1153336
       _cons |   .3313258   .0621307     5.33   0.000     .2095519    .4530998
------------------------------------------------------------------------------
```

**注意:** `'pr'` 是 Stata 的 `pr(n)`/`pr(a, b)` 家族，而不是单一概率，因此需要传 `n=`。频数权重受支持，按行展开实现。

### `NegativeBinomial`

**Stata 指令:** `nbreg yod x1 x2`

负二项回归，NB2——Stata 默认的 `nbreg`。离散参数是 statsmodels 的 `alpha`，`Var = mu + alpha*mu^2`，与 Stata 默认的参数化相同；它在对数尺度上估计，报告为 `/lnalpha`，`e(alpha)` 为其指数。优化器用 BFGS 而非 Newton，因为一旦 `alpha` 进入参数向量，从 Poisson 初值出发的 Newton 步会发散。`e(aic)` 会被存下，且与 `estat_ic` 一致。

**签名**

```python
ws.NegativeBinomial(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`NegativeBinomial.from_formula`**

```python
NegativeBinomial.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`NegativeBinomial.fit`**

```python
NegativeBinomial.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, level: 'float | None' = None, constraints: 'Any' = None, eform: 'bool' = False, nolrtest: 'bool' = False) -> 'StataResults'
```

**示例**

```python
d = base.assign(yod=base.ycnt ** 2)
ws.NegativeBinomial.from_formula('yod ~ x1 + x2', d).fit().summary(style='stata')
```

**输出**

```text

Negative binomial regression                            Number of obs =    200
                                                        LR chi2(2)    =  33.33
Dispersion: mean                                        Prob > chi2   = 0.0000
Log likelihood = -472.86915                             Pseudo R2     = 0.0340

------------------------------------------------------------------------------
         yod | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5272863    .090853     5.80   0.000     .3492177    .7053549
          x2 |   .0058863   .0894056     0.07   0.948    -.1693455     .181118
       _cons |   1.194401   .0912093    13.10   0.000     1.015634    1.373168
-------------+----------------------------------------------------------------
    /lnalpha |   .2630268   .1342525                     -.0001032    .5261568
-------------+----------------------------------------------------------------
       alpha |   1.300862   .1746439                      .9998968    1.692416
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 469.33              Prob >= chibar2 = 0.000
```

**注意:** `e(ll_c)` 是在 Poisson（即 `alpha = 0`）极限处的对数似然，`e(chi2_c)` 是它与 `e(ll)` 之差的二倍；在本数据上 `e(chi2_c)` 精确复现 `2*(e(ll) - e(ll_c))`，因此离散检验可直接由这些宏得到。未注册 `'score'` 预测类型，因为得分会是每个方程一列；`'pr'` 同样需要 `n=`。

### `NegativeBinomialNB1`

**Stata 指令:** `nbreg yod x1 x2, dispersion(constant)`

常数离散参数的负二项回归，NB1，即 Stata 的 `nbreg, dispersion(constant)`，其中 `Var = mu*(1 + delta)` 对均值是线性的，而非二次的。它与 `NegativeBinomial` 是不同的模型、不同的似然，因此单独成类，而不是后者上的一个选项。离散参数报告为 `/lndelta`，`e(delta)` 为其指数；似然依照 `nbreg_al.ado` 实现，其 gamma 项使用的是 `mu/delta` 而不是 `mu`。

**签名**

```python
ws.NegativeBinomialNB1(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None, exposure: 'Any' = None, offset: 'Any' = None) -> 'None'
```

**`NegativeBinomialNB1.from_formula`**

```python
NegativeBinomialNB1.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`NegativeBinomialNB1.fit`**

```python
NegativeBinomialNB1.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Any' = None, ssc: 'Any' = None, *, maxiter: 'int' = 200, tol: 'float | None' = None, strict: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(yod=base.ycnt ** 2)
ws.NegativeBinomialNB1.from_formula('yod ~ x1 + x2', d).fit().summary(style='stata')
```

**输出**

```text

Negative binomial (NB1)                                 Number of obs =    200
                                                        LR chi2(2)    =  31.44
Log likelihood = -473.81429                             Prob > chi2   = 0.0000

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .439003   .0744434     5.90   0.000     .2930967    .5849093
          x2 |     .00851   .0752843     0.11   0.910    -.1390445    .1560645
       _cons |   1.242011   .0957695    12.97   0.000     1.054306    1.429715
    /lndelta |   1.602285   .1626415     9.85   0.000     1.283513    1.921056
------------------------------------------------------------------------------
```

**注意:** 没有 `e(aic)`、`e(bic)` 与 `e(r2_p)`，且 `e(cmd)` 是描述性字符串 `'Negative binomial (NB1)'` 而非 Stata 命令名，因此 `predict` 不为其注册任何类型：需要信息准则时请调用 `estat_ic`。稳健与聚类 VCE 会按名称被拒绝——只实现了 `cov_type='nonrobust'`。

### `ZeroInflatedPoisson`

**Stata 指令:** `zip ycnt x1 x2, inflate(x3)`

零膨胀 Poisson，即 Stata 的 `zip`。计数方程是 Poisson，膨胀方程是 `inflate=` 所指定变量上的二值 logit；两个区块出现在同一张表中，膨胀部分的行以 `inflate#` 为前缀。`e(n_zero)` 与 `e(n_nonzero)` 统计估计样本中的零与非零个数。当 `inflate=None` 时没有混合成分，模型就是普通 Poisson 回归，用同一似然拟合。

**签名**

```python
ws.ZeroInflatedPoisson(endog: 'Any', exog: 'Any', *, inflate_exog: 'Any' = None, inflate_names: 'list[str] | None' = None, param_names: 'list[str] | None' = None) -> 'None'
```

**`ZeroInflatedPoisson.from_formula`**

```python
ZeroInflatedPoisson.from_formula(formula: 'str', data: 'pd.DataFrame', *, inflate: 'str | None' = None, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, offset: 'Any' = None, exposure: 'Any' = None, inflate_link: 'str' = 'logit') -> "'_ZeroInflatedBaseT'"
```

**`ZeroInflatedPoisson.fit`**

```python
ZeroInflatedPoisson.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, irr: 'bool' = False, zip: 'bool' = False, nolrtest: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.ZeroInflatedPoisson.from_formula('ycnt ~ x1 + x2', base, inflate='x3').fit().summary(style='stata')
```

**输出**

```text

Zero-inflated Poisson regression                        Number of obs =    200
Inflation model: logit                                  Nonzero obs   =    148
                                                        Zero obs      =     52
                                                        LR chi2(2)    =  33.03
Log likelihood = -299.2566                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
        ycnt | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ycnt         |
          x1 |   .3327988   .0562969     5.91   0.000     .2224588    .4431387
          x2 |   .0039316   .0591759     0.07   0.947     -.112051    .1199142
       _cons |   .3681895    .076191     4.83   0.000     .2188578    .5175212
-------------+----------------------------------------------------------------
inflate      |
          x3 |  -.3229142    1.02266    -0.32   0.752    -2.327292    1.681463
       _cons |  -3.374413    1.49132    -2.26   0.024    -6.297347     -.45148
------------------------------------------------------------------------------
```

**注意:** `predict` 只支持 `'xb'`、`'n'`、`'pr'` 与 `'stdp'`；`'stdf'` 及其他任何类型都会被拒绝。`'pr'` 是膨胀概率 `logistic(w'g)`，不是计数概率；若模型以 `inflate=None` 拟合，调用它会报错。`e(df_m)` 只计主方程中常数项以外的回归元，因此打印的 `LR chi2` 自由度小于 `e(rank)`。

### `ZeroInflatedNegativeBinomial`

**Stata 指令:** `zinb yz x1 x2, inflate(x3)`

零膨胀负二项回归，NB2，即 Stata 的 `zinb`。它由一条负二项计数方程加一条 logit 膨胀方程组成；离散参数在对数尺度上估计为 `/lnalpha`，与 `nbreg` 的存法一致。出于与 `NegativeBinomial` 相同的原因，它使用准牛顿优化器。当 `inflate=None` 时退化为普通的 NB2 拟合。

**签名**

```python
ws.ZeroInflatedNegativeBinomial(endog: 'Any', exog: 'Any', *, inflate_exog: 'Any' = None, inflate_names: 'list[str] | None' = None, param_names: 'list[str] | None' = None) -> 'None'
```

**`ZeroInflatedNegativeBinomial.from_formula`**

```python
ZeroInflatedNegativeBinomial.from_formula(formula: 'str', data: 'pd.DataFrame', *, inflate: 'str | None' = None, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, offset: 'Any' = None, exposure: 'Any' = None, inflate_link: 'str' = 'logit') -> "'_ZeroInflatedBaseT'"
```

**`ZeroInflatedNegativeBinomial.fit`**

```python
ZeroInflatedNegativeBinomial.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, irr: 'bool' = False, zip: 'bool' = False, nolrtest: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
rng = np.random.default_rng(0)
mu = np.exp(0.4 + 0.6 * base.x1 + 0.2 * base.x2)
cnt = rng.negative_binomial(1 / 0.8, 1 / (1 + 0.8 * mu))
d = base.assign(yz=np.where(rng.uniform(size=200) < 1 / (1 + np.exp(-base.x3)), 0, cnt))
ws.ZeroInflatedNegativeBinomial.from_formula('yz ~ x1 + x2', d, inflate='x3').fit().summary(style='stata')
```

**输出**

```text

Zero-inflated negative binomial regression              Number of obs =    200
Inflation model: logit                                  Nonzero obs   =     66
                                                        Zero obs      =    134
                                                        LR chi2(2)    =  25.08
Log likelihood = -235.1402                              Prob > chi2   = 0.0000

------------------------------------------------------------------------------
          yz | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
yz           |
          x1 |   .5236618   .1212459     4.32   0.000     .2860241    .7612994
          x2 |   .3066021   .1051964     2.91   0.004     .1004208    .5127833
       _cons |   .5377476   .1747463     3.08   0.002     .1952512     .880244
-------------+----------------------------------------------------------------
inflate      |
          x3 |   .8042542    .250549     3.21   0.001     .3131873    1.295321
       _cons |   .2901487   .2802628     1.04   0.301    -.2591562    .8394536
    /lnalpha |  -.9198024   .5600427    -1.64   0.101    -2.017466    .1778612
-------------+----------------------------------------------------------------
       alpha |   .3985978   .2232318                       .132992    1.194659
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 25.08               Prob >= chibar2 = 0.000
```

**注意:** `predict` 只提供 `'xb'`、`'n'`、`'pr'` 与 `'stdp'`；`'pr'` 是膨胀概率，当 `inflate=None` 时会报错。若数据没有真正的超额零，膨胀方程不可识别：估计会被推向边界，信息矩阵可能奇异，此时报告为 `ConvergenceError`，而不是给出一张满是巨大标准误的表。

### `TruncatedPoisson`

**Stata 指令:** `ztp ycnt x1 x2`

截断到 `[lower, upper]` 的 Poisson 回归——`lower=1` 且无上界时即 Stata 的 `ztp`，其他限制则为 `tpoisson`；`model_name`（`e(cmd)`）随之变化，因此同一个类会按限制的不同报告 `ztp` 或 `tpoisson`。每个观测都必须落在限制之内：构造函数会抛出 `ConsistencyError` 并说明有多少观测越界，而不是静默剔除。

**签名**

```python
ws.TruncatedPoisson(endog: 'Any', exog: 'Any', *, lower: 'float | None' = 1, upper: 'float | None' = None, param_names: 'list[str] | None' = None, dispersion: 'str' = 'mean') -> 'None'
```

**`TruncatedPoisson.from_formula`**

```python
TruncatedPoisson.from_formula(formula: 'str', data: 'pd.DataFrame', *, lower: 'float | None' = 1, upper: 'float | None' = None, subset: 'Any' = None, weights: 'str | None' = None, weight_type: 'str | None' = None, offset: 'Any' = None, exposure: 'Any' = None, dispersion: 'str' = 'mean') -> "'_TruncatedBaseT'"
```

**`TruncatedPoisson.fit`**

```python
TruncatedPoisson.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, irr: 'bool' = False, zip: 'bool' = False, nolrtest: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base[base.ycnt > 0]
ws.TruncatedPoisson.from_formula('ycnt ~ x1 + x2', d).fit().summary(style='stata')
```

**输出**

```text

Zero-truncated Poisson regression                       Number of obs =    148
                                                        LR chi2(2)    =  35.95
                                                        Prob > chi2   = 0.0000
Log likelihood = -187.9949                              Pseudo R2     = 0.0873

------------------------------------------------------------------------------
        ycnt | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3660199     .07135     5.13   0.000     .2261764    .5058634
          x2 |   .0715222   .0709734     1.01   0.314     -.067583    .2106274
       _cons |   .3364123    .088168     3.82   0.000     .1636061    .5092184
------------------------------------------------------------------------------
```

**注意:** 截断意味着越界的行本就不在样本中，因此调用方必须先取子集——本类不会替你取子集，这与 `TruncatedRegress` 的行为相反。`predict` 只提供 `'xb'`、`'n'` 与 `'stdp'`，没有 `'pr'`。

### `TruncatedNegativeBinomial`

**Stata 指令:** `tnbreg yod x1, ll(1)`

截断到 `[lower, upper]` 的负二项回归，即 Stata 的 `tnbreg`。NB2 离散参数与斜率一同估计，报告为 `/lnalpha`；与 `TruncatedPoisson` 一样，数据必须已经取到限制内部的子集，否则构造函数会报错。`predict` 只提供 `'xb'`、`'n'` 与 `'stdp'`。

**签名**

```python
ws.TruncatedNegativeBinomial(endog: 'Any', exog: 'Any', *, lower: 'float | None' = 1, upper: 'float | None' = None, param_names: 'list[str] | None' = None, dispersion: 'str' = 'mean') -> 'None'
```

**`TruncatedNegativeBinomial.from_formula`**

```python
TruncatedNegativeBinomial.from_formula(formula: 'str', data: 'pd.DataFrame', *, lower: 'float | None' = 1, upper: 'float | None' = None, subset: 'Any' = None, weights: 'str | None' = None, weight_type: 'str | None' = None, offset: 'Any' = None, exposure: 'Any' = None, dispersion: 'str' = 'mean') -> "'_TruncatedBaseT'"
```

**`TruncatedNegativeBinomial.fit`**

```python
TruncatedNegativeBinomial.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float | None' = None, strict: 'bool' = False, irr: 'bool' = False, zip: 'bool' = False, nolrtest: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base[base.ycnt > 0].assign(yod=lambda f: f.ycnt ** 2)
ws.TruncatedNegativeBinomial.from_formula('yod ~ x1', d).fit().summary(style='stata')
```

**输出**

```text

Truncated negative binomial regression                  Number of obs =    148
Truncation point = 1                                    LR chi2(1)    =  19.31
                                                        Prob > chi2   = 0.0000
Log likelihood = -360.61677                             Pseudo R2     = 0.0261

------------------------------------------------------------------------------
         yod | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .5768009   .1302024     4.43   0.000     .3216089     .831993
       _cons |   .8655399   .2784322     3.11   0.002     .3198227    1.411257
-------------+----------------------------------------------------------------
    /lnalpha |   .9244485   .4734448                     -.0034863    1.852383
-------------+----------------------------------------------------------------
       alpha |   2.520478   1.193307                      .9965198    6.374995
------------------------------------------------------------------------------
LR test of alpha=0: chibar2(01) = 19.31               Prob >= chibar2 = 0.000
```

**注意:** 当负二项退化到 Poisson 极限时，优化器会警告未完全收敛；系数表仍会输出，因此在采信离散参数之前请先看该警告。未注册 `'pr'` 或 `'score'` 类型。

### `Tobit`

**Stata 指令:** `tobit ycens x1 x2, ll(0)`

带左和/或右删失的 Tobit 回归，即 Stata 的 `tobit`，默认 `lower=0`，与 Stata 的 `ll(0)` 一致。删失观测贡献其删失概率，未删失观测贡献正态密度；`/sigma` 被估计，`e(sigma) = var_e` 由之导出。`e(N_lc)`、`e(N_rc)` 与 `e(N_unc)` 分别统计左删失、右删失与未删失观测个数，`e(df_r)` 为残差自由度。

**签名**

```python
ws.Tobit(endog: 'Any', exog: 'Any', *, lower: 'float | None' = 0.0, upper: 'float | None' = None, param_names: 'list[str] | None' = None) -> 'None'
```

**`Tobit.from_formula`**

```python
Tobit.from_formula(formula: 'str', data: 'pd.DataFrame', *, lower: 'float | None' = 0.0, upper: 'float | None' = None, subset: 'Any' = None, pweight: 'str | None' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, offset: 'Any' = None) -> "'Tobit'"
```

**`Tobit.fit`**

```python
Tobit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 1000, tol: 'float | None' = None, strict: 'bool' = False, start_params: 'np.ndarray | None' = None, constraints: 'Any' = None, eform: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Tobit.from_formula('ycens ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

Tobit regression                                    Number of obs     =    200
                                                           Uncensored =    158
Limits: Lower =    0                                    Left-censored =     42
        Upper = +inf                                   Right-censored =      0

                                                    LR chi2(2)        = 112.26
                                                    Prob > chi2       = 0.0000
Log likelihood = -252.67183                         Pseudo R2         = 0.1818

------------------------------------------------------------------------------
       ycens | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .849565   .0730346    11.63   0.000     .7055396    .9935905
          x2 |   .0661611   .0717033     0.92   0.357    -.0752391    .2075613
       _cons |   .9811939   .0729483    13.45   0.000     .8373387    1.125049
-------------+----------------------------------------------------------------
 var(e.ycens)|   .9382956   .1089417                      .7462808    1.179715
------------------------------------------------------------------------------
```

**注意:** `tobit` 不存 `e(aic)`；`estat_ic` 会按需计算 AIC 与 BIC，因此准则仍然可用。`predict` 提供 `'xb'`、`'stdp'`、`'stdf'`、`'e'`、`'ystar'`、`'pr'` 与 `'residuals'`；`'e'` 与 `'ystar'` 用 `lower=`/`upper=` 传入删失界限，而不传时 `'pr'` 对每个观测都返回 1，因为默认区间覆盖整条实轴。只实现了 `cov_type='nonrobust'`。

### `TruncatedRegress`

**Stata 指令:** `truncreg y x1 x2, ll(0)`

截断回归，即 Stata 的 `truncreg`。每个观测贡献正态密度除以落在限制区间内的概率，且至少要给出一个限制。处于或超出限制的观测被从估计样本中剔除并报告个数：`e(N_bf)` 是截断前的观测数，因此 `e(N_bf) - e(N)` 即被剔除的个数，也就是 Stata 打印的 `(N obs truncated)`。

**签名**

```python
ws.TruncatedRegress(endog: 'Any', exog: 'Any', *, lower: 'float | None' = None, upper: 'float | None' = None, param_names: 'list[str] | None' = None) -> 'None'
```

**`TruncatedRegress.from_formula`**

```python
TruncatedRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, lower: 'Any' = None, upper: 'float | None' = None, subset: 'Any' = None, pweight: 'str | None' = None, offset: 'str | None' = None) -> "'TruncatedRegress'"
```

**`TruncatedRegress.fit`**

```python
TruncatedRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float' = 1e-10, strict: 'bool' = False, constraints: 'Any' = None, eform: 'bool' = False, het: 'Sequence[str] | None' = None, lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.TruncatedRegress.from_formula('y ~ x1 + x2', base, lower=0.0).fit().summary(style='stata')
```

**输出**

```text

Limit: Lower =    0                             Number of obs     =  151
       Upper = +inf                             Wald chi2(2)      = 65.66
                                                Prob > chi2       = 0.0000
Log likelihood = -169.3211                      Pseudo R2         = 0.1635

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |    .663382   .0974006     6.81   0.000     .4724803    .8542837
          x2 |  -.4890241   .0918258    -5.33   0.000    -.6689994   -.3090489
       _cons |   1.234907   .1145144    10.78   0.000     1.010463    1.459351
-------------+----------------------------------------------------------------
      /sigma |   .9158148   .0717031    12.77   0.000     .7752793     1.05635
------------------------------------------------------------------------------
```

**注意:** 与 `TruncatedPoisson` 相反，本类会自行剔除越界的行并给出警告，而不是报错，因为 `truncreg` 的样本本就由限制定义。被剔除的个数是模型上的属性（`_n_truncated`），并**不**存入 `e()`：`e()` 遵循 `truncreg.sthlp`，其中没有这个标量——请用 `e(N_bf) - e(N)`。`predict` 提供 `'xb'`、`'stdp'`、`'stdf'`、`'residuals'` 与 `'fitted'`。

### `IntervalRegress`

**Stata 指令:** `intreg lo hi x1`

区间回归，即 Stata 的 `intreg`，用双边公式 `'lo hi ~ x'` 书写。每个观测只知区间：`lower < upper` 为区间删失，`lower == upper` 为精确观测值，某一端缺失表示该侧删失。`e(N_int)`、`e(N_lc)`、`e(N_rc)` 与 `e(N_unc)` 统计这四类，`/lnsigma` 被估计，`e(sigma)` 由之导出。

**签名**

```python
ws.IntervalRegress(lower: 'Any', upper: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None) -> 'None'
```

**`IntervalRegress.from_formula`**

```python
IntervalRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, pweight: 'str | None' = None, offset: 'str | None' = None) -> "'IntervalRegress'"
```

**`IntervalRegress.fit`**

```python
IntervalRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float' = 1e-10, strict: 'bool' = False, constraints: 'Any' = None, eform: 'bool' = False, het: 'Sequence[str] | None' = None, lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(lo=np.floor(base.y1), hi=np.floor(base.y1) + 1)
ws.IntervalRegress.from_formula('lo hi ~ x1', d).fit().summary(style='stata')
```

**输出**

```text

Interval regression                                 Number of obs     =    200
                                                           Uncensored =      0
                                                        Left-censored =      0
                                                       Right-censored =      0
                                                       Interval-cens. =    200

                                                    LR chi2(1)        =  59.68
Log likelihood = -292.97704                         Prob > chi2       = 0.0000

------------------------------------------------------------------------------
       lo hi | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6033076   .0723364     8.34   0.000     .4615308    .7450844
       _cons |   .9150882   .0741437    12.34   0.000     .7697692    1.060407
-------------+----------------------------------------------------------------
    /lnsigma |   .0063061   .0540379     0.12   0.907    -.0996063    .1122184
-------------+----------------------------------------------------------------
       sigma |   1.006326   .0543798                      .9051938    1.118757
------------------------------------------------------------------------------
```

**注意:** 若所有 `hi - lo` 相对模型残差尺度都极小，`sigma` 会被推向零，其余参数的标准误将变得不可用（大于所报数值）——此时拟合本质上成了精确插值，请给出与结果尺度相称的区间宽度。`predict` 提供 `'xb'`、`'stdp'`、`'stdf'`、`'e'`、`'ystar'`、`'pr'` 与 `'fitted'`；在此 `'e'`、`'ystar'`、`'fitted'` 都返回线性预测值，且没有 `'residuals'` 类型。

### `Heckman`

**Stata 指令:** `heckman yselect x1, select(sel = x3)`

Heckman 样本选择模型，即 Stata 的 `heckman`，写作 `'y ~ x + select(s ~ z)'`。选择方程是在全样本上的 probit；结果方程只在 `s == 1` 处拟合，未选中的观测以 `y` 缺失为标志，因此结果列在未选中行上可以是 NaN。`fit(method='twostep')`（默认）是两步法，把逆米尔斯比作为回归元加入，并有 `e(lambda) = rho*sigma`；`fit(method='ml')` 拟合联合似然，参数为 `/athrho` 与 `/lnsigma`。

**签名**

```python
ws.Heckman(outcome: 'np.ndarray', outcome_exog: 'np.ndarray', selection: 'np.ndarray', selection_exog: 'np.ndarray', *, outcome_names: 'Sequence[str]', selection_names: 'Sequence[str]', selected: 'np.ndarray', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`Heckman.from_formula`**

```python
Heckman.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, pweight: 'str | None' = None, offset: 'str | None' = None, selection_offset: 'str | None' = None) -> "'Heckman'"
```

**`Heckman.fit`**

```python
Heckman.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, method: 'str | None' = None, maxiter: 'int' = 200, strict: 'bool' = False, constraints: 'Any' = None, first: 'bool' = False, lrmodel: 'bool' = False, rhomethod: 'str' = 'rhosigma', level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Heckman.from_formula('yselect ~ x1 + select(sel ~ x3)', base).fit().summary(style='stata')
```

**输出**

```text

Heckman selection model                                 Number of obs =    124
                                                        Wald chi2(1)  = 228.30
                                                        Prob > chi2   = 0.0000
Log likelihood = -94.069719                             Pseudo R2     = 0.4061

------------------------------------------------------------------------------
             | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
-------------+----------------------------------------------------------------
y            |
          x1 |   .6667734    .044129    15.11   0.000     .5802821    .7532646
      lambda |  -.1293741   .1393244    -0.93   0.353    -.4024449    .1436968
       _cons |   1.026394   .0807803    12.71   0.000     .8680676     1.18472
-------------+----------------------------------------------------------------
select       |
          x3 |   .8066883   .1199658     6.72   0.000     .5715598    1.041817
       _cons |   .4765848    .105997     4.50   0.000     .2688345     .684335
------------------------------------------------------------------------------
-------------+----------------------------------------------------------------
         rho | -.24996944   (fraction of variance due to u_i)
------------------------------------------------------------------------------
```

**注意:** 两步法结果不存 `e(aic)`（两步估计量不是联合模型的 ML 拟合），`e(N_selected)`/`e(N_nonselected)` 划分样本，而 `e(N)` 是全样本量，尽管打印的 `Number of obs` 是选中样本数。在 ML 路径上 `e(aic)` 会被存下，且等于 `-2*e(ll) + 2*k`，与 `estat_ic` 一致。标准误是两步 M 估计的夹心形式，而非朴素 OLS 标准误。`predict` 提供 `'xb'`、`'stdp'`、`'stdf'`、`'fitted'`、`'psel'`、`'ycond'`、`'yexpected'`、`'mills'` 与 `'nshazard'`。

### `EndogenousTreatmentRegress`

**Stata 指令:** `etregress ytreat x1, treat(treat = x3)`

用控制函数法实现的内生处理回归，即 Stata 的 `etregress`，写作 `'y ~ x + treat(t ~ z)'`。处理方程是在全样本上的 probit，其广义残差被加入结果回归，从而吸收两个误差项之间的相关；与 `Heckman` 不同，处理组与对照组的 `y` 都可观测，因此每一行都进入结果方程。处理指示变量会被自动加入结果方程，若在公式中再写一次也不会重复。

**签名**

```python
ws.EndogenousTreatmentRegress(outcome: 'np.ndarray', outcome_exog: 'np.ndarray', treatment: 'np.ndarray', treatment_exog: 'np.ndarray', *, outcome_names: 'Sequence[str]', treatment_names: 'Sequence[str]', treated: 'np.ndarray', model_data: 'pd.DataFrame | None' = None) -> 'None'
```

**`EndogenousTreatmentRegress.from_formula`**

```python
EndogenousTreatmentRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, pweight: 'str | None' = None, poutcomes: 'bool' = False) -> "'EndogenousTreatmentRegress'"
```

**`EndogenousTreatmentRegress.fit`**

```python
EndogenousTreatmentRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, method: 'str' = 'control', maxiter: 'int' = 200, strict: 'bool' = False, constraints: 'Any' = None, hazard: 'bool' = False, first: 'bool' = False, lrmodel: 'bool' = False, poutcomes: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.EndogenousTreatmentRegress.from_formula('ytreat ~ x1 + treat(treat ~ x3)', base).fit().summary(style='stata')
```

**输出**

```text

Linear regression with endogenous treatment             Number of obs =    200
Estimator: Two-step                                     Wald chi2(2)  = 142.69
                                                        Prob > chi2   = 0.0000
Log likelihood = -281.73931                             Pseudo R2     = 0.2059

---------------------------------------------------------------------------------
                | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
----------------+----------------------------------------------------------------
----------------+----------------------------------------------------------------
y               |
          _cons |   .8850983   .1885729     4.69   0.000     .5155021    1.254694
             x1 |    .776287   .0686343    11.31   0.000     .6417662    .9108077
          treat |   1.539547   .2729629     5.64   0.000      1.00455    2.074545
         lambda |  -.0033512   .1888875    -0.02   0.986    -.3735639    .3668615
----------------+----------------------------------------------------------------
treat           |
          _cons |   .5573098   .1093099     5.10   0.000     .3430664    .7715532
             x3 |   .8581738   .1263191     6.79   0.000     .6105928    1.105755
---------------------------------------------------------------------------------
----------------+----------------------------------------------------------------
         rho | -.00342009   (fraction of variance due to u_i)
---------------------------------------------------------------------------------
```

**注意:** `e(N)` 是全样本量，`e(N_treated)` 是处理组个数。标准误是两步 M 估计的夹心形式（`e(se_corrected) = 1`），既非朴素 OLS 标准误，也非 Stata 的 ML 标准误。`predict` 提供 `'xb'`、`'stdp'`、`'stdf'`、`'fitted'`、`'cte'`、`'yctrt'`、`'ycntrt'`、`'ptrt'` 与 `'xbtrt'`，即处理组/对照组条件均值、处理概率与处理方程的线性指数。

### `Frontier`

**Stata 指令:** `frontier y x1 x2, distribution(halfnormal)`

随机生产前沿，即 Stata 的 `frontier`。模型为 `y = x'b + v - u`，其中 `v` 是对称的双边误差，`u` 是单边无效率项；接受 `distribution='halfnormal'`（默认）或 `'exponential'`，截断正态变体未实现，会抛出 `UnsupportedError`。表中按对数方差尺度报告 `/lnsig2v` 与 `/lnsig2u`，`e()` 中则带有导出的 `sigma_v`、`sigma_u`、`sigma2_v`、`sigma2_u`、`lambda` 与 `gamma`。

**签名**

```python
ws.Frontier(endog: 'Any', exog: 'Any', *, param_names: 'Sequence[str]', distribution: 'str' = 'halfnormal', model_data: 'pd.DataFrame | None' = None, cost: 'bool' = False, uhet: 'str | None' = None, vhet: 'str | None' = None, cm: 'str | None' = None) -> 'None'
```

**`Frontier.from_formula`**

```python
Frontier.from_formula(formula: 'str', data: 'pd.DataFrame', *, distribution: 'str' = 'halfnormal', subset: 'Any' = None, freq_weights: 'str | None' = None, pweight: 'str | None' = None, cost: 'bool' = False, uhet: 'str | Sequence[str] | None' = None, vhet: 'str | Sequence[str] | None' = None, cm: 'str | Sequence[str] | None' = None) -> "'Frontier'"
```

**`Frontier.fit`**

```python
Frontier.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, technique: 'str | None' = None, strict: 'bool' = False, constraints: 'Any' = None, cost: 'bool | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Frontier.from_formula('y ~ x1 + x2', base).fit().summary(style='stata')
```

**输出**

```text

Stoc. frontier normal/half-normal model                 Number of obs =    200
                                                        Wald chi2(2)  = 180.57
Log likelihood = -291.49689                             Prob > chi2   = 0.0000

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8347526   .0727708    11.47   0.000     .6921246    .9773807
          x2 |  -.5112541   .0737976    -6.93   0.000    -.6558948   -.3666135
       _cons |   1.768313   .3472315     5.09   0.000     1.087752    2.448874
    /lnsig2v |  -.2832232   .3824229    -0.74   0.459    -1.032758    .4663118
-------------+----------------------------------------------------------------
    /lnsig2u |  -.0917742   .8897731                     -1.835698    1.652149
-------------+----------------------------------------------------------------
     sigma_u |   .9551498                                        0           .
------------------------------------------------------------------------------
```

**注意:** 没有 `e(aic)` 或 `e(bic)`，模型检验是 Wald 统计量（`e(chi2type)='Wald'`），对「无无效率项」模型的似然比统计量存于 `e(lr_chi2)`，其 p 值存于 `e(p_lr)`。`predict` 未为 `frontier` 注册任何类型，因此预测只能经由宏或手工完成。

### `PanelLogit`

**Stata 指令:** `xtlogit yb x1, fe`

面板 logit，即 Stata 的 `xtlogit`，`method` 可为 `'fe'`、`'re'` 或 `'pa'`，`model_name` 相应设为 `'xtlogit, fe'`、`'xtlogit, re'` 或 `'xtlogit, pa'`。`fe` 是 Chamberlain 条件似然：结果从不变化的组被剔除，`e(N_drop)` 与 `e(N_group_drop)` 记录其代价，模型无截距，检验为 LR。`re` 是带高斯随机效应的积分似然，用自适应 Gauss-Hermite 求积，把 `/lnsig2u` 作为参数存下，并给出 `e(sigma_u)` 与 `e(rho)`。

**签名**

```python
ws.PanelLogit(endog: 'Any', exog: 'Any', groups: 'Any', *, param_names: 'Sequence[str]', method: 'str', model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelLogit.from_formula`**

```python
PanelLogit.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, method: 'str' = 're', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, offset: 'Any' = None) -> "'PanelLogit'"
```

**`PanelLogit.fit`**

```python
PanelLogit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, intpoints: 'int' = 12, maxiter: 'int' = 500, strict: 'bool' = False, eform: 'bool' = False, constraints: 'Any' = None, corr: 'str' = 'exchangeable', lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelLogit.from_formula('yb ~ x1', base, entity='firm', method='fe').fit().summary(style='stata')
```

**输出**

```text
note: multiple positive outcomes within groups encountered.
note: 3 groups (15 obs) omitted because of all positive or
      all negative outcomes.

Conditional fixed-effects logistic regression        Number of obs    =    185
Group variable: firm                                 Number of groups =     37

                                                     Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

                                                     LR chi2(1)       =  13.54
Log likelihood = -71.492167                          Prob > chi2      = 0.0002

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6103907   .1789248     3.41   0.001     .2597045    .9610769
```

**注意:** `method='pa'` 是带可交换工作相关的 GEE，**不是**似然：它不存 `e(ll)`、`e(ll_0)`、`e(r2_p)`、`e(aic)` 或 `e(bic)`，模型检验是 Wald 统计量，并以 `e(estimator)='gee'` 标记。`fe` 路径上的 `e(ll_0)` 是在保留样本上仅含常数项的 logit，这正是 LR 统计量可比的原因。三者都没有注册任何 `predict` 类型。

### `PanelProbit`

**Stata 指令:** `xtprobit ybp x1, re`

面板 probit，即 Stata 的 `xtprobit`，仅有随机效应。它与 `xtlogit, re` 是同一个积分，只把逻辑分布换成正态分布函数；把 `/lnsig2u` 作为参数存下，并给出 `e(sigma_u)` 与 `e(rho)`。其他任何 `method` 都会抛出 `UnsupportedError`：Stata 在此形态下没有固定效应或总体平均的 `xtprobit`，因为 probit 没有可供条件的充分统计量。

**签名**

```python
ws.PanelProbit(endog: 'Any', exog: 'Any', groups: 'Any', *, param_names: 'Sequence[str]', method: 'str', model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelProbit.from_formula`**

```python
PanelProbit.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, method: 'str' = 're', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, offset: 'Any' = None) -> "'PanelProbit'"
```

**`PanelProbit.fit`**

```python
PanelProbit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, intpoints: 'int' = 12, maxiter: 'int' = 500, strict: 'bool' = False, method: 'str | None' = None, constraints: 'Any' = None, corr: 'str' = 'exchangeable', lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(ybp=(base.ypanel > 1).astype(int))
ws.PanelProbit.from_formula('ybp ~ x1', d, entity='firm', method='re').fit().summary(style='stata')
```

**输出**

```text

Random-effects probit regression                     Number of obs    =    200
Group variable: firm                                 Number of groups =     40

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(1)     =  31.47
Log likelihood = -115.42465                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
         ybp | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .6975478   .1243358     5.61   0.000     .4538541    .9412415
       _cons |  -.1688001    .133342    -1.27   0.206    -.4301456    .0925454
-------------+----------------------------------------------------------------
    /lnsig2u |  -1.211642   .6409632                     -2.467907    .0446229
-------------+----------------------------------------------------------------
     sigma_u |   .5456263   .1748632                      .2911393    1.022562
         rho |   .2294106   .1133104                      .0781389    .5111539
------------------------------------------------------------------------------
LR test of rho=0: chibar2(01) = 5.54                   Prob >= chibar2 = 0.009
```

**注意:** `method='fe'` 与 `method='pa'` 会按名称被拒绝，报错为 `method='fe' is not available; supported: 're'`（`'pa'` 同），而不是静默映射为 `re`。在组内相关很弱的二值结果上，`/lnsig2u` 的估计可能被推得很负，于是 `sigma_u` 实际为零——这是模型撞到边界，而非未收敛。

### `PanelPoisson`

**Stata 指令:** `xtpoisson ycnt x1, fe`

面板 Poisson，即 Stata 的 `xtpoisson`，`method` 可为 `'fe'` 或 `'re'`。`fe` 以组总量 `S_i = sum_t y_it` 为条件，精确消去组效应（即多项分布归约），因此是真正的似然，`S_i = 0` 的组被剔除。`re` 使用与 Poisson 共轭的 gamma 随机效应，组似然有闭式，不涉及求积；离散参数报告为 `/lnalpha`，`e(alpha)` 为其指数。

**签名**

```python
ws.PanelPoisson(endog: 'Any', exog: 'Any', groups: 'Any', *, param_names: 'Sequence[str]', method: 'str', model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelPoisson.from_formula`**

```python
PanelPoisson.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, method: 'str' = 're', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, distribution: 'str' = 'gamma') -> "'PanelPoisson'"
```

**`PanelPoisson.fit`**

```python
PanelPoisson.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, intpoints: 'int' = 12, maxiter: 'int' = 500, strict: 'bool' = False, constraints: 'Any' = None, corr: 'str' = 'exchangeable', lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelPoisson.from_formula('ycnt ~ x1', base, entity='firm', method='fe').fit().summary(style='stata')
```

**输出**

```text

Conditional fixed-effects Poisson regression         Number of obs    =    200
Group variable: firm                                 Number of groups =     40

                                                     Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

                                                     Wald chi2(1)     =  25.31
Log likelihood = -203.70227                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
        ycnt | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3128918   .0621933     5.03   0.000     .1909953    .4347884
```

**注意:** `method='pa'` 会被拒绝（`supported: 'fe', 're'`）。`fe` 似然没有截距——组效应吸收了它，似然在常数方向上完全平坦——因此 patsy 的截距被移除而不是估计。本类不填 `e(ivar)` 与 `e(tvar)`，因此打印的 `Group variable:` 行显示为 `.`，尽管 `e(N_g)` 确实统计了组数。`predict` 未注册任何类型。

### `PanelNbRegress`

**Stata 指令:** `xtnbreg ycnt x1, fe`

条件固定效应负二项，即 Stata 的 `xtnbreg, fe`，且只有 `fe` 可用。Stata 最大化的是 Hausman-Hall-Griliches（1984）条件核，而非条件 Poisson 核：离散参数通过 `ln Gamma(lam + y) - ln Gamma(lam)` 项进入，这正是同一数据上 `xtnbreg, fe` 与 `xtpoisson, fe` 报告不同标准误的原因。`e(estimator)='hhg_conditional_ml'` 与 `e(quasi_likelihood)=1` 标记这一点，`e(ll)` 是最大化的条件对数核——也就是 Stata 在 `Log likelihood` 下打印的值。

**签名**

```python
ws.PanelNbRegress(endog: 'Any', exog: 'Any', groups: 'Any', *, param_names: 'Sequence[str]', method: 'str', model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelNbRegress.from_formula`**

```python
PanelNbRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, method: 'str | None' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None) -> "'PanelNbRegress'"
```

**`PanelNbRegress.fit`**

```python
PanelNbRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, intpoints: 'int' = 12, maxiter: 'int' = 500, strict: 'bool' = False, irr: 'bool' = False, eform: 'bool' = False, level: 'float | None' = None, constraints: 'Any' = None, corr: 'str' = 'exchangeable') -> 'StataResults'
```

**示例**

```python
ws.PanelNbRegress.from_formula('ycnt ~ x1', base, entity='firm', method='fe').fit().summary(style='stata')
```

**输出**

```text

Conditional FE negative binomial regression          Number of obs    =    200
Group variable: firm                                 Number of groups =     40

                                                     Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

                                                     Wald chi2(1)     =  25.31
Log likelihood = -203.70227                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
        ycnt | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .3128918   .0621933     5.03   0.000     .1909953    .4347884
       _cons |   23.17064   38374.96     0.00   1.000    -75190.37    75236.71
```

**注意:** 目标函数是准似然，因此 `e(ll)` 并非数据的似然，也不存 AIC/BIC。与 Stata 一样，`_cons` 属于参数向量，但目标函数在该方向上近乎平坦——给每个 `lam_it` 加常数几乎不改变核——所以它的估计值（及其巨大的标准误）依赖优化器，而斜率不然；去掉常数项会改变斜率，因此予以保留。

### `PanelTobit`

**Stata 指令:** `xttobit ycensp x1, re`

随机效应 Tobit，即 Stata 的 `xttobit`，仅有随机效应。潜在结果为 `y*_it = x_it'b + u_i + e_it`，其中 `u_i ~ N(0, sigma_u^2)`、`e_it ~ N(0, sigma_e^2)`，并在 `lower` 和/或 `upper` 处删失。两个方差成分分别报告为 `sigma_u` 与 `sigma_e`，`e(rho) = sigma_u^2/(sigma_u^2 + sigma_e^2)`；积分使用 Stata 的自适应 Gauss-Hermite（`e(intmethod)='mvaghermite'`），`e(intpoints)` 默认为 12。

**签名**

```python
ws.PanelTobit(*args: 'Any', lower: 'float | None' = 0.0, upper: 'float | None' = None, **kwargs: 'Any') -> 'None'
```

**`PanelTobit.from_formula`**

```python
PanelTobit.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, lower: 'float | None' = 0.0, upper: 'float | None' = None, method: 'str' = 're', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, offset: 'Any' = None) -> "'PanelTobit'"
```

**`PanelTobit.fit`**

```python
PanelTobit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, intpoints: 'int' = 12, maxiter: 'int' = 500, strict: 'bool' = False, tobit: 'bool' = False, lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
d = base.assign(ycensp=np.clip(base.ypanel, 0.0, None))
ws.PanelTobit.from_formula('ycensp ~ x1', d, entity='firm', method='re').fit().summary(style='stata')
```

**输出**

```text

Random-effects tobit regression                      Number of obs    =    200
Group variable: firm                                 Number of groups =     40

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

Integration method: mvaghermite                      Integration pts. =     12

                                                     Wald chi2(1)     =  80.89
Log likelihood = -271.51546                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
      ycensp | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7848094   .0872606     8.99   0.000     .6137818     .955837
       _cons |     .76606   .1536465     4.99   0.000     .4649183    1.067202
    /sigma_u |    .805724   .1338449     6.02   0.000     .5433928    1.068055
    /sigma_e |   1.066372   .0732741    14.55   0.000     .9227575    1.209987
-------------+----------------------------------------------------------------
         rho |   .3634196    .084375                      .2147814    .5363624
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 29.97              Prob >= chibar2 = 0.000
```

**注意:** `method='fe'` 会被拒绝（`supported: 're'`）。求积点数的收益是有上限的——12 是 Stata 的默认值，也是本模块的默认值，在性态良好的面板上增加点数并不改变估计。本类同样不填 `e(ivar)`，因此表头的 `Group variable:` 显示 `.`，而 `e(N_g)` 仍统计组数。`xttobit` 未注册任何 `predict` 类型。


## 时间序列、多元与面板单位根

### `ARIMA`

**Stata 指令:** `arima y, arima(1,1,0)`

以极大似然估计 ARIMA 与 SARIMA，底层封装 statsmodels 的状态空间 ARIMA。`fit()` 返回 `StataResults` 且 `dist="z"`，因此表头打印 Wald 卡方，与 Stata `arima` 一致，而不是 F 检验。`trend` 默认为 `"n"`（无常数项），因为 Stata 的默认也是如此；规格中含截距时请显式指定 `trend="c"`。`e(ar_max)` 与 `e(ma_max)` 是含季节阶数相乘后的有效滞后阶，与 Stata 的报告方式一致。

**签名**

```python
ws.ARIMA(endog: 'Any', order: 'tuple[int, int, int]' = (1, 0, 0), seasonal_order: 'tuple[int, int, int, int]' = (0, 0, 0, 0), *, trend: 'str | None' = None, exog: 'Any' = None) -> 'None'
```

**`ARIMA.fit`**

```python
ARIMA.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, technique: 'str | None' = None, strict: 'bool' = False, constraints: 'Any' = None, diffuse: 'bool' = False, condition: 'bool' = False, p0: 'float | None' = None, state0: 'float | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.ARIMA(pd.Series(np.cumsum(np.random.default_rng(1).normal(size=120))), order=(1, 1, 0)).fit().summary(style='stata')
```

**输出**

```text
ARIMA regression

Sample: 2 thru 120                              Number of obs     =        119
                                                Wald chi2(1)      =       0.63
Log likelihood = -148.9368                      Prob > chi2       =          .

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
-------------+----------------------------------------------------------------
ARMA         |
          ar |
         L1. |   -.063494   .0801579    -0.79   0.428    -.2206007    .0936127
-------------+----------------------------------------------------------------
      /sigma |   .8458687   .0522437    16.19   0.000      .743473    .9482644
       _cons |  -.0557782   .0747213    -0.75   0.455    -.2022291    .0906728
------------------------------------------------------------------------------
```

**注意:** 对含差分的模型，`e(N)` 是差分之后估计样本的大小（对 120 点的 I(1) 序列这里是 119），而打印的 “Number of obs” 是序列全长——两者本就不同，Stata 自己的 `estat ic` 用的是较小的那个。此外 `fit()` 只接受 `cov_type="nonrobust"`，其他取值会直接报错。

### `GARCH`

**Stata 指令:** `arch y, arch(1) garch(1)`

GARCH 与 EGARCH 波动率模型，对应 Stata 的 `arch`。参数为 `alpha[i]`（ARCH）、`beta[i]`（GARCH）、`gamma[i]`（非对称项，`o=1` 时为 GJR-GARCH），另有 `mu` 与 `omega`；`vol="EGARCH"` 切换波动率方程，`dist="t"` 切换新息分布。有两个默认值刻意取 Stata 的约定而非底层 `arch` 包的约定：`cov_type="opg"`（BHHH 标准误，即 Stata 的 `e(vcetype) = "OPG"`）与 `presample="stata"`，后者把方差递推的起点取为去均值残差平方的均值，而不是指数加权的回推值。

**签名**

```python
ws.GARCH(endog: 'Any', *, p: 'int' = 1, q: 'int' = 1, o: 'int' = 0, vol: 'str' = 'GARCH', dist: 'str' = 'normal', mean: 'str' = 'Constant', noconstant: 'bool' = False, tarch: 'int | None' = None, abarch: 'int | None' = None, atarch: 'int | None' = None, narch: 'int | None' = None, narchk: 'int | None' = None, parch: 'int | None' = None, pgarch: 'int | None' = None, aarch: 'int | None' = None, nparch: 'int | None' = None, saarch: 'int | None' = None, archm: 'bool' = False, archmlags: 'int' = 1) -> 'None'
```

**`GARCH.fit`**

```python
GARCH.fit(self, *, strict: 'bool' = False, maxiter: 'int' = 1000, cov_type: 'str' = 'opg', presample: 'str' = 'stata', max_presample_iter: 'int' = 5, constraints: "'Mapping[str, float] | None'" = None, condobs: 'int | None' = None, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.GARCH(pd.Series(np.random.default_rng(1).normal(size=200) * 0.01), p=1, q=1).fit().summary(style='stata')
```

**输出**

```text
ARCH family regression

Sample: 1 thru 200                              Number of obs     =        200
                                                Wald chi2(.)      =          .
Log likelihood = 654.1268                       Prob > chi2       =          .

------------------------------------------------------------------------------
             |                 OPG
           y | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
y            |
       _cons |  -.0007738   .0006318    -1.22   0.221    -.0020121    .0004644
-------------+----------------------------------------------------------------
ARCH         |
        arch |
         L1. |   .1120477   .0937573     1.20   0.232    -.0717131    .2958085
       garch |
         L1. |   .5346294   .3813036     1.40   0.161    -.2127119    1.281971
       _cons |   .0000306   .0000295     1.04   0.300    -.0000273    .0000885
------------------------------------------------------------------------------
```

**注意:** 这两个覆盖并不能让估计值与 Stata 完全相同：在参考 GARCH(1,1) 序列上，参数约 1.8e-4、标准误约 1.5e-4 的相对差距是有记录可查的；源码模块把原因追溯到 Stata 对第一个观测的处理与它的停机点，而不是公式差异。`e(archi)` 记录了实际使用的初始方差。

### `VAR`

**Stata 指令:** `var a b, lags(1)`

多序列向量自回归，对应 Stata 的 `var`。endog 参数是 `(n_obs, n_variables)` 数组，`names` 为方程命名。`fit()` 返回 `VARResults` 而非 `StataResults`：默认报告极大似然的残差协方差（每个方程的残差平方和除以 `T`，也就是 Stata 存入 `e(Sigma)` 与 `e(V)` 的量），`ml=False` 则复现 Stata 的 `var ..., dfk`。`select_order()` 返回 Stata `var_select_order` 打印的 AIC/BIC/HQIC/FPE 表，而不是悄悄替你挑一个滞后阶。

**签名**

```python
ws.VAR(endog: 'Any', lags: 'int | None' = 1, *, trend: 'str' = 'c', names: 'Sequence[str] | None' = None, time: 'Any' = None, exog: 'Any' = None, exog_names: 'Sequence[str] | None' = None) -> 'None'
```

**`VAR.from_formula`**

```python
VAR.from_formula(formula: 'str', data: 'Any', *, lags: 'int | None' = 1, trend: 'str' = 'c', subset: 'Any' = None, time: 'Any' = None, exog: 'Any' = None, exog_names: 'Sequence[str] | None' = None) -> "'VAR'"
```

**`VAR.fit`**

```python
VAR.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, ml: 'bool' = True, constraints: 'Any' = None, level: 'float | None' = None) -> "'VARResults'"
```

**示例**

```python
d = np.column_stack([np.cumsum(np.random.default_rng(1).normal(size=100)), np.cumsum(np.random.default_rng(2).normal(size=100))])
ws.VAR(d, lags=1, names=['a', 'b']).fit().estat_ic()
```

**输出**

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |         99          .  -255.3751       6   522.7501   538.3208
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

**注意:** `VARResults` 没有 `.summary()`，调用 `summary(style="stata")` 会抛 `AttributeError`；请改用 `estat_ic()`、`estat_summarize()`、`stata_params`/`stata_param_names`、`granger_causality()` 或 `irf()`。另外 `granger_causality()` 是在**拟合结果自身**的名字里解析 caused/causing，而不是在传给 `VAR` 的 `names=` 里——用 `names=['a','b']` 建的模型仍然只认 `y1`/`y2`，写成 `'a'` 会抛 `ValueError`。

### `VECM`

**Stata 指令:** `vec a b, rank(1) lags(1)`

向量误差修正模型，对应 Stata 的 `vec`。`coint_rank` 是协整秩，通常先由 `johansen()` 读出；该方法对应 `vec_rank`，返回迹统计量与最大特征值统计量，并附上 Stata 打印的临界值。系数入口为 `beta`（协整向量）、`alpha`（调整速度）与 `gamma`（短期项），`e()` 载荷携带 Stata 的命名，如 `k_ce`、`k_ar_diff`、`r2_1`、`r2_2`。

**签名**

```python
ws.VECM(endog: 'Any', *, coint_rank: 'int' = 1, lags: 'int' = 1, deterministic: 'str' = 'co', names: 'Sequence[str] | None' = None, bconstraints: 'Any' = None) -> 'None'
```

**`VECM.fit`**

```python
VECM.fit(self, cov_type: 'str | None' = None, *, level: 'float | None' = None) -> 'Any'
```

**示例**

```python
d = np.column_stack([np.cumsum(np.random.default_rng(1).normal(size=100)), np.cumsum(np.random.default_rng(2).normal(size=100))])
ws.VECM(d, coint_rank=1, lags=1, names=['a', 'b']).fit().beta
```

**输出**

```text
[[1.      ]
 [3.174865]]
```

**注意:** `johansen()` 的临界值是 Stata 使用的 Johansen (1995) 表，而非 statsmodels 的 Osterwald-Lenum 值；在临界数据上会改变秩的选择（5% 为 3.76 对 3.8415）。90% 一列为 `nan`，因为 Stata 的 ado 只硬编码了 95% 与 99%。`VECMResults.summary()` 现已复现 Stata 的完整 `vec` 表，包括协整方程的 `_cons`。仍有一处**已接受的差异**：`Cointegrating equations` 块中的 `chi2`。它是 beta 自由项的联合 Wald 统计量 `b' V_beta^-1 b`；Stata 在内部构造 `V_beta`，其**非对角项**至关重要（mpyr.dta 上相关系数为 -0.3986，因此本包只算对角和得到 927.74，而 Stata 打印 794.1155）。两边的 `P>chi2` 都是 `0.0000`。Stata 不通过 `e()` 暴露 `V_beta`，而 statsmodels 的 beta 协方差相关性不符（-0.451 对 -0.399），故无法重建；详见 GUIDE.zh-CN.md。

### `PanelUnitroot`

**Stata 指令:** `xtunitroot ips ypanel   /   xtunitroot llc ypanel`

面板单位根检验，提供 Im-Pesaran-Shin（`test="ips"`）与 Levin-Lin-Chu（`test="llc"`）两种方法，对应 Stata 的 `xtunitroot`。`from_formula` 通过 `entity=` 与 `time=` 接收面板标识；`fit()` 返回 `PanelUnitRootResult`，携带 Stata 的 `r()` 标量，因为 `xtunitroot` 是 r 类命令，不存 `e(b)` 或 `e(V)`。两种方法都要求强平衡且无缺口的面板，本实现对非平衡面板直接拒绝，而不是悄悄采用恰好对齐的那部分行。

**签名**

```python
ws.PanelUnitroot(values: 'Any', codes: 'np.ndarray', sizes: 'np.ndarray', *, test: 'str' = 'ips', lags: 'int | None' = None, trend: 'bool' = False, noconstant: 'bool' = False, demean: 'bool' = False, variable_name: 'str | None' = None) -> 'None'
```

**`PanelUnitroot.from_formula`**

```python
PanelUnitroot.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, test: 'str' = 'ips', lags: 'int | None' = None, trend: 'bool' = False, noconstant: 'bool' = False, demean: 'bool' = False, subset: 'Any' = None) -> "'PanelUnitroot'"
```

**`PanelUnitroot.fit`**

```python
PanelUnitroot.fit(self, *, level: 'float | None' = None) -> 'PanelUnitRootResults'
```

**示例**

```python
ws.PanelUnitroot.from_formula('ypanel ~ 1', base, entity='firm', time='year', test='ips').fit().r
```

**输出**

```text
{'test': 'ips', 't-bar': -2.443828941269152, 't-tilde-bar': -1.3462848052625447, 'Z-t-bar': -4.423070314618218, 'N_t': 5.0, 'lags': 0.0, 'Zt': -1.9851960161510092, 'p': 0.02356133369222999}
```

**注意:** `trend=True`、`noconstant=True` 与 `demean=True` 可以传入，但会抛 `UnsupportedError`，因为每一项都会改变查表值而这些表未被转录。短面板上 `lags=1` 还可能抛 `ConsistencyError`（“a panel has no residual degrees of freedom in its ADF regression”）——无滞后这一默认值才是复现 Stata 默认的取法。

### `IpsResults`

**Stata 指令:** `xtunitroot ips ypanel   (the r() results it returns)`

`im_pesaran_shin` 与 `XtUnitroot(test="ips").fit()` 返回的对象：t-bar、t-tilde-bar 与 Z-t-tilde-bar 统计量，附在 Z 统计量上的 p 值，面板维度以及插值所用的矩。`str()` 打印 Stata `xtunitroot ips` 打印的那段内容，`r` 属性把字段映射到 Stata 的 `r()` 标量（`r(N)`、`r(N_g)`、`r(N_t)`、`r(tbar)`、`r(ttildebar)`、`r(Zt)`、`r(p)`）。

**签名**

```python
ws.IpsResults(tbar: 'float', ttildebar: 'float', zt: 'float', zttildebar: 'float', pvalue: 'float', critical: 'dict[str, float]', n_groups: 'int', n_periods: 'int', observations: 'int', mean_t: 'float', var_t: 'float', mean_ttilde: 'float', var_ttilde: 'float') -> None
```

**示例**

```python
ws.im_pesaran_shin(base, variable='ypanel', entity='firm', time='year')
```

**输出**

```text
Im-Pesaran-Shin unit-root test
  t-bar     -2.4438
  t-tilde-bar -1.3463
  Z-t-tilde-bar -1.9852  p = 0.0236
  N = 40 panels x 5 periods
```

**注意:** `critical` 实际是空字典：固定 N 的精确临界值（IPS 表 2）尚未实现，代码宁可抛 `UnsupportedError` 也不从别的表里填一个数，因此 `r()` 里没有 `cv_1`/`cv_5`/`cv_10`。只有 t-bar 没有 p 值，这一点与 Stata 相同。

### `LlcResults`

**Stata 指令:** `xtunitroot llc ypanel   (the r() results it returns)`

`levin_lin_chu` 与 `XtUnitroot(test="llc").fit()` 返回的对象：未调整 t（`td`）、偏差调整后的 t*（`tds`）、长期与短期标准差之比 `sbar`、调整矩 `mu_adj`/`sig_adj`、Bartlett 核带宽 `hac_lags` 以及 ADF 滞后阶 `adf_lags`。`str()` 打印 Stata `xtunitroot llc` 打印的三行内容，`pvalue_tds` 是调整后统计量的左尾正态 p 值。

**签名**

```python
ws.LlcResults(tds: 'float', td: 'float', ttilde: 'float', sbar: 'float', nu_hat: 'float', nu_se: 'float', var_ep: 'float', mu_adj: 'float', sig_adj: 'float', pvalue_tds: 'float', pvalue_td: 'float | None', n_groups: 'int', n_periods: 'int', observations: 'int', adf_lags: 'int', hac_lags: 'int') -> None
```

**示例**

```python
ws.levin_lin_chu(base, variable='ypanel', entity='firm', time='year')
```

**输出**

```text
Levin-Lin-Chu unit-root test
  Unadjusted t   -15.8380
  Adjusted t*    -17.2339   p = 0.0000
  40 panels x 5 periods
```

**注意:** 与 `IpsResult` 和 `UnitRootResult` 不同，`LlcResult` 没有 `r` 属性，因此 Stata 的 `r()` 名字需要由字段手工拼出。`pvalue_td` 在未选择无常数模型时为 `None`，因为 Stata 只为那种情形列出 p 值。

### `UnitRootResults`

**Stata 指令:** `dfuller y   /   pperron y   /   kpss y`

`ws.unitroot` 为单变量序列返回的对象：`test`（描述性名称）、`statistic`、`pvalue`、实际使用的滞后阶或 Newey-West 截断、观测数、临界值区间以及用文字表述的原假设。`str()` 打印 Stata `dfuller`/`pperron`/`kpss` 打印的那段内容，`r` 属性按 Stata 的名字给出 `r()` 标量——`r(Zt)`、`r(N)`、`r(lags)`、`r(p)`（`pperron` 为 `r(pval)`，`kpss` 为 `r(stat)`）以及 `r(cv_1)`/`r(cv_5)`/`r(cv_10)`。

**签名**

```python
ws.UnitRootResults(test: 'str', statistic: 'float', pvalue: 'float', lags: 'int' = 0, observations: 'int' = 0, critical: 'Mapping[str, float]' = <factory>, null: 'str' = '', regression: 'str' = 'c') -> None
```

**示例**

```python
ws.unitroot(np.cumsum(np.random.default_rng(1).normal(size=120)), test='adf', regression='c')
```

**输出**

```text

Dickey–Fuller test for unit root          Number of obs  = 119
Variable: y                               Number of lags =   0

H0: Random walk without drift, d = 0

                                       Dickey–Fuller
                   Test      -------- critical value ---------
              statistic           1%           5%          10%
--------------------------------------------------------------
 Z(t)            -1.496       -3.504       -2.889       -2.579
--------------------------------------------------------------
MacKinnon approximate p-value for Z(t) = 0.5356.
```

**注意:** 打印的临界值并非 MacKinnon 响应面数值：`dfuller.ado` 对一张六点表按 N 线性插值，这里给的就是那张表的数，因此区间与 Stata 打印的一致。p 值仍然是 MacKinnon 的。`kpss` 的原假设是反的——其 `H0` 为平稳，Stata 也不为它存 MacKinnon p 值。

### `Manova`

**Stata 指令:** `manova y1 y2 = treat`

单因素多元方差分析，对应 Stata 的 `manova`。注意公式写法：两侧用 `=` 而不是 `~` 分隔，因此 `from_formula("y1 y2 = g", data)` 读起来与 Stata 命令完全一致。每个响应变量都对同一个因子回归，组间与组内平方和矩阵只构造一次；`fit()` 返回 `ManovaResult`，携带 Wilks' lambda 与 Rao F。Stata 通过 `manovatest` 打印的其余多元统计量也会计算，并可通过 `multivariate_tests()` 取出。

**签名**

```python
ws.Manova(responses: 'np.ndarray', groups: 'Any', *, term: 'str' = 'group', noconstant: 'bool' = False, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`Manova.from_formula`**

```python
Manova.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, weights: 'Any' = None, noconstant: 'bool' = False, weight_type: 'str | None' = None) -> "'Manova'"
```

**`Manova.fit`**

```python
Manova.fit(self, *, level: 'float | None' = None) -> 'ManovaResults'
```

**示例**

```python
ws.Manova.from_formula('y1 y2 = treat', base).fit()
```

**输出**

```text
MANOVA treat
  Wilks' lambda = 0.9925
  F(2, 197) = 0.75   p = 0.4740
```

**注意:** 只支持一个因子，不支持协变量：右端有多个项的公式会抛 `UnsupportedError`，而不是去拟合别的东西。非整数的数值型因子会被拒绝，诊断信息用的是 Stata 自己的说法，因为 Stata 的 `manova` 会把这种变量当作连续协变量，而本实现未实现协变量。

### `ManovaResults`

**Stata 指令:** `manova y1 y2 = treat   (followed by manovatest)`

单因素 MANOVA 的结果：`wilks_lambda`、Rao F 近似 `F` 及其分子分母自由度 `df1`/`df2` 与 p 值 `p`、因子名 `term`，以及逐方程的拟合行（`r2_by_equation`、`rmse_by_equation`、`f_by_equation`、`p_f_by_equation`），与 Stata 的逐方程表对应。`df` 是 Stata 为该因子给出的假设自由度（`g - 1`），与 `df1` 不是同一个量。`multivariate_tests()` 返回全部四个统计量——Wilks' lambda、Pillai 迹、Lawley-Hotelling 迹与 Roy 最大根——名称沿用 `manovatest` 的写法。

**签名**

```python
ws.ManovaResults(wilks_lambda: 'float', df: 'float', df1: 'float', df2: 'float', F: 'float', p: 'float', term: 'str' = 'group', nobs: 'int' = 0, groups: 'int' = 0, statistics: 'Mapping[str, float]' = <factory>, n_equations: 'int' = 0, noconstant: 'bool' = False, r2_by_equation: "'Sequence[float]'" = <factory>, rmse_by_equation: "'Sequence[float]'" = <factory>, f_by_equation: "'Sequence[float]'" = <factory>, p_f_by_equation: "'Sequence[float]'" = <factory>, depvar_names: "'Sequence[str]'" = <factory>, design_matrix: 'Any' = None, coefficients: 'Any' = None, fitted_values: 'Any' = None, responses: 'Any' = None, wtype: 'str' = '', wexp: 'str' = '') -> None
```

**示例**

```python
ws.Manova.from_formula('y1 y2 = treat', base).fit().multivariate_tests()
```

**输出**

```text
{"Wilks' lambda": 0.9924503215154242, "Pillai's trace": 0.007549678484575742, 'Lawley-Hotelling trace': 0.007607109717137019, "Roy's largest root": 0.007549678484575742}
```

**注意:** `df_hypothesis`/`df_error`/`f_statistic`/`pvalue` 作为旧字段名的别名保留，因此 `df1` 与 `df_hypothesis` 不可互换。索取某次拟合未记录的统计量会抛 `KeyError` 而不是返回 `nan`，这样“不可得”就不会被误当成“算出来是零”。


## 处理效应与调查数据

### `DIDRegress`

**Stata 指令:** `didregress (y x1) (treat), group(firm) time(year)`

双向固定效应双重差分，对应 Stata 的 `didregress`。Stata 的两个括号块作为前两个参数传入：结果块（因变量，随后是协变量）与处理块（恰好一个 0/1 指示变量），`group=` 指定被吸收单位固定效应的单位，`time=` 指定时期。两个固定效应都是被吸收而非生成虚拟变量，报告的 ATET 即处理系数。默认协方差按 `group()` 聚类，与 Stata 相同。

**签名**

```python
ws.DIDRegress(outcome: 'Any', treatment: 'Any', data: 'pd.DataFrame', *, group: 'str', time: 'str', covariates: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, continuous: 'bool' = False, no_gteffects: 'bool' = False) -> 'None'
```

**`DIDRegress.from_formula`**

```python
DIDRegress.from_formula(outcome: 'Any', treatment: 'Any', data: 'pd.DataFrame', *, group: 'str', time: 'str', covariates: 'Any' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'DIDRegress'"
```

**`DIDRegress.fit`**

```python
DIDRegress.fit(self, cov_type: 'str' = 'cluster', *, wildbootstrap: 'bool' = False, wild_reps: 'int' = 500, wild_seed: 'int' = 20240601, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.DIDRegress.from_formula('y', 'treat', base, group='firm', time='year').fit().summary(style='stata')
```

**输出**

```text
Treatment and time information

Time variable: year
Control:       treat = 0
Treatment:     treat = 1
-----------------------------------
             |   Control  Treatment
-------------+---------------------
Group        |
        firm |         0         40
-------------+---------------------
Time         |
     Minimum |         .          1
     Maximum |         .          3
-----------------------------------

Difference-in-differences regression                       Number of obs = 200
Data type: Repeated cross-sectional

                                  (Std. err. adjusted for 40 clusters in firm)
------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   .2838325   .2816428     1.01   0.320    -.2858438    .8535088
Note: ATET estimate adjusted for group effects and time effects.
```

**注意:** 单独的 `"y"` 表示**没有**协变量，与 Stata 的 `(y)` 块完全一致；要包含协变量请写 `"y x1"`，或用 `covariates="all"` 显式推断所有随时间变化的数值列。不随时间变化的处理指示变量就是单位固定效应本身，因此会被 `ConsistencyError` 拒绝（对应 Stata 的 r(198) 共线性诊断），而不是报告求解器剩下的值。`e(r2)`、`e(r2_a)`、`e(rmse)`、`e(F)`、`e(ll)` 是 westata 的增补，并非经 Stata 验证的输出。

### `PanelDIDRegress`

**Stata 指令:** `xtdidregress (y x1) (treat), group(firm) time(year)`

面板双重差分，对应 Stata 的 `xtdidregress`。估计量与 `DIDRegress` 是同一个双向固定效应回归，在平衡面板上 ATET 完全相同；差别只在自由度约定：面板单位效应嵌套在 `group()` 聚类变量之内，因此不计入 `(N-1)/(N-K)` 因子。于是聚类标准误是两者中较小的那个，这正是 Stata 自身输出里 `didregress` 与 `xtdidregress` 的差别。

**签名**

```python
ws.PanelDIDRegress(outcome: 'Any', treatment: 'Any', data: 'pd.DataFrame', *, group: 'str', time: 'str', covariates: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, continuous: 'bool' = False, no_gteffects: 'bool' = False) -> 'None'
```

**`PanelDIDRegress.from_formula`**

```python
PanelDIDRegress.from_formula(outcome: 'Any', treatment: 'Any', data: 'pd.DataFrame', *, group: 'str', time: 'str', covariates: 'Any' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'DIDRegress'"
```

**`PanelDIDRegress.fit`**

```python
PanelDIDRegress.fit(self, cov_type: 'str' = 'cluster', *, wildbootstrap: 'bool' = False, wild_reps: 'int' = 500, wild_seed: 'int' = 20240601, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelDIDRegress.from_formula('y', 'treat', base, group='firm', time='year').fit().summary(style='stata')
```

**输出**

```text
Treatment and time information

Time variable: year
Control:       treat = 0
Treatment:     treat = 1
-----------------------------------
             |   Control  Treatment
-------------+---------------------
Group        |
        firm |         0         40
-------------+---------------------
Time         |
     Minimum |         .          1
     Maximum |         .          3
-----------------------------------

Difference-in-differences regression                       Number of obs = 200
Data type: Longitudinal

                                  (Std. err. adjusted for 40 clusters in firm)
------------------------------------------------------------------------------
             |               Robust
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |   .2838325   .2517466     1.13   0.266    -.2253731     .793038
Note: ATET estimate adjusted for panel effects and time effects.
```

**注意:** 与 `didregress` 不同，这种写法要求真正的面板：重复的 `(group, time)` 单元会抛 `ConsistencyError`，诊断沿用 Stata `panel_set` 的说法（“repeated time values within panel”）。非平衡面板仍可估计；与 `DIDRegress` 完全一致这一点只在平衡面板上有保证并经过测试。

### `TreatmentEffectResults`

**Stata 指令:** `teffects ipw / aipw / nnmatch / ra   (the table they print)`

四个 `teffects` 估计量共用的结果类型：`estimand`（"ATE" 或 "ATET"）、效应值及其标准误、基于正态的 `z` 与双侧 `pvalue`、95% Wald 区间，以及 `potential_outcomes` 映射 `{"0": (mean, se), "1": (mean, se)}`，对应 Stata 的 `POmean` 行。`se_method` 记录标准误的产生方式，表头字段 `nobs`、`estimator`、`outcome_model`、`treatment_model` 复现 Stata 在表格上方打印的那一段。`e` 属性把表格映射成 `e()` 风格的标量，如 `atet`、`se_atet`、`ci_lower`。

**签名**

```python
ws.TreatmentEffectResults(estimand: 'str', estimate: 'float', std_err: 'float', z: 'float', pvalue: 'float', ci_lower: 'float', ci_upper: 'float', potential_outcomes: 'dict[str, tuple[float, float]]' = <factory>, se_method: 'str' = 'influence function', nobs: 'int' = 0, estimator: 'str' = '', outcome_model: 'str' = '', treatment_model: 'str' = '', weights: 'Any' = None, matching: 'dict[str, Any]' = <factory>) -> None
```

**示例**

```python
r = ws.IPW.from_formula('ytreat', 'treat', base, covariates=['x1', 'x2'], estimand='atet').fit()
r.e
```

**输出**

```text
{'N': 200.0, 'atet': 1.5423356362095726, 'se_atet': 0.1505521705826877, 'z_atet': 10.244526068539653, 'p_atet': 1.2523713423322037e-24, 'ci_lower': 1.2472588040731742, 'ci_upper': 1.837412468345971, 'estimator': 'inverse probability weighting', 'outcome_model': 'none', 'treatment_model': 'logit', 'se_method': 'influence function', 'po0': 0.8694097819079406, 'se_po0': 0.13823329458547928, 'po1': 2.4117454181175133, 'se_po1': 0.11180252552264044}
```

**注意:** `NearestNeighbourMatching` 的 `se_method` 是 `"Abadie-Imbens approximation"`，其余三个是 `"influence function"`，因此调用方不必猜某个标准误是否与 Stata 一致。潜在结果均值单独存储，而不是由效应反推，因为估计量可能在错误的水平上得到正确的差值。`with_header()` 需要四个表头关键字参数并返回副本，因为该 dataclass 是冻结的。

### `IPW`

**Stata 指令:** `teffects ipw (ytreat) (treat x1 x2) (x1 x2)`

逆概率加权，对应 Stata 的 `teffects ipw`。先用 logit 处理模型为每个观测给出倾向得分，报告的 ATE 是两个处理组**归一化**（Hajek）加权均值之差，而不是加权和的简单比值。ATET 则用几率 `p/(1-p)` 把对照组的权重重标定到处理组分布上。`estimand="atet"` 切换报告的是哪一个。

**签名**

```python
ws.IPW(y: 'Any', treated: 'Any', x: 'Any', *, estimand: 'str' = 'ate', tmodel: 'str' = 'logit', omodel: 'str' = 'linear', weights: 'Any' = None, weight_type: 'str | None' = None, vce: 'Any' = None, clusters: 'Any' = None) -> 'None'
```

**`IPW.from_formula`**

```python
IPW.from_formula(outcome: 'str', treatment: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> 'Any'
```

**`IPW.fit`**

```python
IPW.fit(self, *, vce: 'Any' = None, clusters: 'Any' = None, level: 'float | None' = None) -> 'TreatmentEffectResults'
```

**示例**

```python
ws.IPW.from_formula('ytreat', 'treat', base, covariates=['x1', 'x2']).fit()
```

**输出**

```text
Treatment-effects estimation
  Number of obs = 200
  Estimator      : inverse probability weighting
  Outcome model  : none
  Treatment model: logit
  ATE        1.559812   se 0.1452071   z   10.74   p 0.0000   [1.275212, 1.844413]
  POmean(0) 0.9280727   se 0.129868
  POmean(1)  2.487885   se 0.1024434
```

**注意:** 归一化不是为了好看：在参考数据上，不做归一化的加权和给出 1.9355，而 Stata 给 1.8882，因为估计出的倾向得分不会恰好加总到各组样本量。标准误是精确的影响函数方差，而不是从某个 OLS 协方差里读出来的数。

### `AIPW`

**Stata 指令:** `teffects aipw (ytreat x1 x2) (treat x1 x2) (x1 x2)`

增广逆概率加权，对应 Stata 的 `teffects aipw`。每个处理组的结果回归先给出一个预测值，再由倾向得分修正其残差，于是处理组插补出的潜在结果是 `yhat1 + t(y - yhat1)/p`，对照组对称。这使估计量具备双重稳健性：结果模型或处理模型之一设定错误，一致性依然成立。

**签名**

```python
ws.AIPW(y: 'Any', treated: 'Any', x: 'Any', *, estimand: 'str' = 'ate', tmodel: 'str' = 'logit', omodel: 'str' = 'linear', weights: 'Any' = None, weight_type: 'str | None' = None, vce: 'Any' = None, clusters: 'Any' = None) -> 'None'
```

**`AIPW.from_formula`**

```python
AIPW.from_formula(outcome: 'str', treatment: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> 'Any'
```

**`AIPW.fit`**

```python
AIPW.fit(self, *, vce: 'Any' = None, clusters: 'Any' = None, level: 'float | None' = None) -> 'TreatmentEffectResults'
```

**示例**

```python
ws.AIPW.from_formula('ytreat', 'treat', base, covariates=['x1', 'x2']).fit()
```

**输出**

```text
Treatment-effects estimation
  Number of obs = 200
  Estimator      : augmented inverse probability weighting
  Outcome model  : linear
  Treatment model: logit
  ATE        1.584398   se 0.1452802   z   10.91   p 0.0000   [1.299654, 1.869142]
  POmean(0) 0.8994778   se 0.1310723
  POmean(1)  2.483876   se 0.1025504
```

**注意:** 标准误包含结果回归与倾向得分模型两方面的贡献——增广后的潜在结果均值既有直接的非光滑部分，也有 `A^-1 m_i` 项；漏掉任何一块都会改变标准误，而点估计却纹丝不动。

### `NearestNeighbourMatching`

**Stata 指令:** `teffects nnmatch (ytreat x1 x2) (treat)`

基于协变量的最近邻匹配，对应 Stata 的 `teffects nnmatch`。每个观测的潜在结果由另一组中最近的 `nneighbor` 个观测插补，距离用协变量样本协方差下的马氏距离——这正是 `teffects nnmatch` 的默认做法。匹配是有放回的，因此一个对照观测可以服务多个处理观测。

**签名**

```python
ws.NearestNeighbourMatching(y: 'Any', treated: 'Any', x: 'Any', *, nneighbor: 'int' = 1, estimand: 'str' = 'ate', metric: 'str' = 'mahalanobis', caliper: 'float | None' = None, tie_tolerance: 'float' = 1e-10, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`NearestNeighbourMatching.from_formula`**

```python
NearestNeighbourMatching.from_formula(outcome: 'str', treatment: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> 'Any'
```

**`NearestNeighbourMatching.fit`**

```python
NearestNeighbourMatching.fit(self, *, level: 'float' = 0.95, bias_adjust: 'Any' = None) -> 'TreatmentEffectResults'
```

**示例**

```python
ws.NearestNeighbourMatching.from_formula('ytreat', 'treat', base, covariates=['x1', 'x2'], nneighbor=3).fit()
```

**输出**

```text
Treatment-effects estimation
  Number of obs = 200
  Estimator      : nearest-neighbor matching
  Outcome model  : none
  Treatment model: logit
  ATE         1.54307   se 0.1620389   z    9.52   p 0.0000   [1.22548, 1.860661]
  POmean(0) 0.9311758   se 0.09722334
  POmean(1)  2.474246   se 0.1296311
  note: standard errors are Abadie-Imbens approximation
```

**注意:** 这是该族中标准误为近似值的唯一一个估计量：`se_method` 显示为 `"Abadie-Imbens approximation"`，明确记录了与 Stata 约 2% 的差距，而不是把这个数当作一致结果呈现。距离度量不是细节——在参考数据上改用欧氏距离会让估计值偏移约 0.25%。

### `RegressionAdjustment`

**Stata 指令:** `teffects ra (ytreat x1 x2) (treat)`

回归调整，对应 Stata 的 `teffects ra`。结果模型在**每个处理组内分别**拟合，然后对每个观测预测两种潜在结果并取平均。允许斜率随组别不同，正是它与“带处理虚拟变量的单一回归”的区别所在；当协变量效应存在异质性时，这也决定了得到的是正确估计还是严重有偏的估计。

**签名**

```python
ws.RegressionAdjustment(y: 'Any', treated: 'Any', x: 'Any', *, estimand: 'str' = 'ate') -> 'None'
```

**`RegressionAdjustment.from_formula`**

```python
RegressionAdjustment.from_formula(outcome: 'str', treatment: 'str', data: 'pd.DataFrame', **kwargs: 'Any') -> 'Any'
```

**`RegressionAdjustment.fit`**

```python
RegressionAdjustment.fit(self, *, vce: 'Any' = None, clusters: 'Any' = None, level: 'float | None' = None) -> 'TreatmentEffectResults'
```

**示例**

```python
ws.RegressionAdjustment.from_formula('ytreat', 'treat', base, covariates=['x1', 'x2']).fit()
```

**输出**

```text
Treatment-effects estimation
  Number of obs = 200
  Estimator      : regression adjustment
  Outcome model  : linear
  Treatment model: none
  ATE        1.583224   se 0.1452821   z   10.90   p 0.0000   [1.298476, 1.867971]
  POmean(0) 0.9002321   se 0.1309727
  POmean(1)  2.483456   se 0.1028893
```

**注意:** 标准误计入了插补预测本身的不确定性，而不只是拟合系数的不确定性：潜在结果均值中直接的非光滑部分属于影响函数的一部分，用 OLS 协方差会低估它。

### `SurveyDesign`

**Stata 指令:** `svyset firm [pweight=w], strata(strata) fpc(fpc)`

声明式复杂抽样设计——`svyset` 的对应物。它记录的是列**名**而非数据，因此同一个设计可以应用到任何带有这些列的帧上；`from_frame` 校验这些列存在，`layout(frame)` 把设计绑定到帧上并给出记账信息（`n_psu`、`n_strata`、`n_pop`、设计自由度 `df_r = #PSU - #strata` 以及逐观测权重）。`psu` 标签只在层内有意义，这一点与 Stata 的约定相同；`fpc` 大于 1 时读作总体 PSU 数，取值在 `(0, 1]` 时读作抽样比。

**签名**

```python
ws.SurveyDesign(psu: 'str', strata: 'str | None' = None, weights: 'str | None' = None, fpc: 'str | None' = None, singleunit: 'str' = 'certainty', poststrata: 'str | None' = None, postweight: 'str | None' = None, subpop: 'str | None' = None, dof: 'int | None' = None, bsrweight: 'Any | None' = None, vce: 'str' = 'linearized') -> None
```

**示例**

```python
ws.SurveyDesign.from_frame(base, psu='firm').layout(base).df_r
```

**输出**

```text
39.0
```

**注意:** `singleunit` 决定只含一个 PSU 的层如何处理：`"certainty"`（该 PSU 贡献为零，也是采集 fixture 时使用的设置）、`"missing"`、`"scaling"` 或 `"centered"`。只有 `certainty` 被采集到的 Stata 输出检验过，因此 `scaling` 与 `centered` 是有文档的近似，而非已验证的算术。未知取值在声明阶段就抛 `ValueError`，不会等到估计时才失败。

### `SurveyMean`

**Stata 指令:** `svy: mean y`

抽样加权均值，对应 `svy: mean`。点估计是 `sum(w y) / sum(w)`；功夫全在方差上：方差由影响函数 `psi_i = w_i (y_i - ybar) / sum(w)` 线性化，再在层内按 PSU 汇总。权重和中心化都属于线性化的一部分，所报告的参考分布是自由度为 `df_r = #PSU - #strata` 的 t 分布。

**签名**

```python
ws.SurveyMean(variables: 'Any', frame: 'pd.DataFrame', design: 'SurveyDesign', *, params: 'np.ndarray', layout: 'SurveyLayout', sample: 'pd.DataFrame') -> 'None'
```

**`SurveyMean.fit`**

```python
SurveyMean.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
b = base.assign(w=np.random.default_rng(1).uniform(0.5, 2.0, len(base)))
ws.SurveyMean.from_frame('y', b, ws.SurveyDesign(psu='firm', weights='w')).fit().summary(style='stata')
```

**输出**

```text
Survey: Mean estimation

Number of strata =   1            Number of obs   =        200
Number of PSUs   =  40            Population size = 252.433526
                                  Design df       =         39

--------------------------------------------------------------
             |             Linearized
             |       Mean   std. err.     [95% conf. interval]
-------------+------------------------------------------------
           y |    1.03929   .1025935      .8317748    1.246805
--------------------------------------------------------------
```

**注意:** 影响函数里漏掉任何一块，点估计都不变而方差会严重失真：在 fixture 设计上，`y_i / sum(w)` 低 65%，`w_i y_i / sum(w)`（有权重但不中心化）低 30%，而 `w_i (y_i - ybar) / sum(w)` 才复现 Stata。设计自由度 `df_r` 没有被强行截断到至少 1，因为那样会悄悄高估精度。

### `SurveyTotal`

**Stata 指令:** `svy: total y`

抽样加权合计，对应 `svy: total`。估计为 `sum(w y)`，影响函数为 `psi_i = w_i y_i`；这里刻意**不**对权重归一化，因为合计估计的是一个总体量，它的量纲本身就是答案的一部分。其余部分——线性化、分层、`df_r = #PSU - #strata` 的参考分布与 fpc 因子——与 `SurveyMean` 共用。

**签名**

```python
ws.SurveyTotal(variables: 'Any', frame: 'pd.DataFrame', design: 'SurveyDesign', *, params: 'np.ndarray', layout: 'SurveyLayout', sample: 'pd.DataFrame') -> 'None'
```

**`SurveyTotal.fit`**

```python
SurveyTotal.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
b = base.assign(w=np.random.default_rng(1).uniform(0.5, 2.0, len(base)))
ws.SurveyTotal.from_frame('y', b, ws.SurveyDesign(psu='firm', weights='w')).fit().summary(style='stata')
```

**输出**

```text
Survey: Total estimation

Number of strata =   1            Number of obs   =        200
Number of PSUs   =  40            Population size = 252.433526
                                  Design df       =         39

--------------------------------------------------------------
             |             Linearized
             |      Total   std. err.     [95% conf. interval]
-------------+------------------------------------------------
           y |   262.3516   26.31999      209.1144    315.5888
--------------------------------------------------------------
```

**注意:** 与 `SurveyMean` 不同，这里的影响函数**不**围绕估计值中心化。把它中心化成 `w_i (y_i - T)` 看似无害，实则不然：在 fixture 设计上会把方差放大约 244,000 倍，因为 `T` 是全局常数，它与不等权重之间的交互项在层内并不抵消。

### `SurveyProportion`

**Stata 指令:** `svy: proportion yb`

一个或多个分类变量的加权比例，对应 `svy: proportion`。每个观测到的水平报告一个系数，按 Stata 的 `variable=level` 形式命名并按水平升序排列，同时给出联合协方差。二值变量的各水平会得到相同的标准误，且估计值完全负相关，因为每个比例就是其指示变量的均值。

**签名**

```python
ws.SurveyProportion(variables: 'Any', frame: 'pd.DataFrame', design: 'SurveyDesign', *, params: 'np.ndarray', indicators: 'np.ndarray', layout: 'SurveyLayout', sample: 'pd.DataFrame', names: 'list[str]') -> 'None'
```

**`SurveyProportion.fit`**

```python
SurveyProportion.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
b = base.assign(w=np.random.default_rng(1).uniform(0.5, 2.0, len(base)))
ws.SurveyProportion.from_frame('yb', b, ws.SurveyDesign(psu='firm', weights='w')).fit().summary(style='stata')
```

**输出**

```text
Survey: Proportion estimation

Number of strata =   1            Number of obs   =        200
Number of PSUs   =  40            Population size = 252.433526
                                  Design df       =         39

--------------------------------------------------------------
             |             Linearized            Logit
             | Proportion   std. err.     [95% conf. interval]
-------------+------------------------------------------------
          yb |
          0  |   .4625698   .0374625      .3882178    .5386245
          1  |   .5374302   .0374625      .4613755    .6117822
--------------------------------------------------------------
```

**注意:** 系数名是形如 `yb=0`、`yb=1` 的字符串，因此按 `param_names` 定位是可靠的读取方式；这些水平是逐列删除缺失值后实际观测到的取值，而不是声明的值标签。

### `SurveyRegress`

**Stata 指令:** `svy: regress y x1 x2`

抽样加权线性回归，对应 `svy: regress`。系数是加权最小二乘——与 `ws.Regress(..., weights=..., weight_type="pweight")` 得到的数值相同，差别只在顺序与命名（斜率在前，常数在最后记作 `_cons`）——因此抽样机制对点估计没有贡献，全部贡献都在方差上。影响函数为 `psi_i = (X'WX)^-1 w_i x_i e_i`，权重与逆交叉积都在线性化之内；模型的 F 统计量是按设计自由度报告的抽样调整 Wald 形式。

**签名**

```python
ws.SurveyRegress(frame: 'pd.DataFrame', formula: 'str', design: 'SurveyDesign', *, X: 'np.ndarray', y: 'np.ndarray', names: 'list[str]', has_constant: 'bool', weights: 'np.ndarray', layout: 'SurveyLayout', sample: 'pd.DataFrame', params: 'np.ndarray', resid: 'np.ndarray', xtwx_inv_xt: 'np.ndarray') -> 'None'
```

**`SurveyRegress.fit`**

```python
SurveyRegress.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
b = base.assign(w=np.random.default_rng(1).uniform(0.5, 2.0, len(base)))
ws.SurveyRegress.from_frame(b, 'y ~ x1 + x2', ws.SurveyDesign(psu='firm', weights='w')).fit().summary(style='stata')
```

**输出**

```text
Survey: Linear regression

Number of strata =   1                            Number of obs   =        200
Number of PSUs   =  40                            Population size = 252.433526
                                                  Design df       =         39
                                                  F(2, 38)        =     101.48
                                                  Prob > F        =     0.0000
                                                  R-squared       =     0.4663

------------------------------------------------------------------------------
             |             Linearized
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8086296    .059397    13.61   0.000     .6884878    .9287714
          x2 |   -.513372   .0751049    -6.84   0.000     -.665286    -.361458
       _cons |   .9758079   .0831066    11.74   0.000     .8077089    1.143907
```

**注意:** 从影响函数里漏掉 `w_i` 或 `(X'WX)^-1`，系数仍然精确而方差会严重失准。基于设计的 `F` 是抽样调整形式 `(d - q + 1)/(d q) * W`，参考分布为 `F(q, d - q + 1)`，并非普通回归的 F；即使系数相同，它也不会等于未加权的 `regress` F。

### `SurveyLogit`

**Stata 指令:** `svy: logit yb x1 x2`

抽样加权逻辑回归，对应 `svy: logit`。它属于伪极大似然：对数似然带上抽样权重，方差由 `psi_i = I^-1 w_i x_i (y_i - p_i)` 线性化，其中 `I = X' diag(w p(1-p)) X`。因变量必须编码为 0/1，常数结果会被拒绝而不是硬拟合。

**签名**

```python
ws.SurveyLogit(frame: 'pd.DataFrame', formula: 'str', design: 'SurveyDesign', *, X: 'np.ndarray', y: 'np.ndarray', names: 'list[str]', has_constant: 'bool', weights: 'np.ndarray', layout: 'SurveyLayout', sample: 'pd.DataFrame', params: 'np.ndarray', probabilities: 'np.ndarray', information_inverse_xt: 'np.ndarray', loglik: 'float', iterations: 'int') -> 'None'
```

**`SurveyLogit.fit`**

```python
SurveyLogit.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
b = base.assign(w=np.random.default_rng(1).uniform(0.5, 2.0, len(base)))
ws.SurveyLogit.from_frame(b, 'yb ~ x1 + x2', ws.SurveyDesign(psu='firm', weights='w')).fit().summary(style='stata')
```

**输出**

```text
Survey: Logistic regression

Number of strata =   1                            Number of obs   =        200
Number of PSUs   =  40                            Population size = 252.433526
                                                  Design df       =         39
                                                  F(2, 38)        =       5.38
                                                  Prob > F        =     0.0087

------------------------------------------------------------------------------
             |             Linearized
          yb | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .4975352   .1496844     3.32   0.002     .1947699    .8003005
          x2 |  -.0758175   .1557108    -0.49   0.629    -.3907723    .2391373
       _cons |   .1178733    .161271     0.73   0.469     -.208328    .4440747
```

**注意:** 在 fixture 设计上，估计值复现 Stata 到约 5e-10 的相对精度，而这个残差是 Stata 的停机容差、不是本代码的：把 Stata 自己发表的系数代回 Stata 自己的得分方程，残差梯度约 1.7e-8，而这里返回的是精确的极大化点。若把一致性容差收紧到 1e-9 以内，断言的就不是本实现而是 Stata 的不是了。


## 重抽样

### `Bootstrap`

**Stata 指令:** `bootstrap, reps(100): regress y x1 x2`

非参数自助法，对应 Stata 的 `bootstrap`。每个重复抽取一个重抽样样本并在其上重新拟合；`fit()` 返回 `StataResults`，标准误即各重复估计的标准差，同时记录 `e(reps)`、`e(seed)` 与 `e(vce) = "bootstrap"`。只支持 `regress` 与 `mean` 两种估计量——Stata 那种任意 `r()` 统计量需要一个小型表达式解释器，取不支持的名字会抛 `UnsupportedError`，而不是悄悄换成别的做法。

**签名**

```python
ws.Bootstrap(frame: 'pd.DataFrame', response: 'np.ndarray', design: 'np.ndarray', param_names: 'Sequence[str]', *, estimator: 'str') -> 'None'
```

**`Bootstrap.from_formula`**

```python
Bootstrap.from_formula(formula: 'str', data: 'pd.DataFrame', *, estimator: 'str' = 'regress', reps: 'int' = 200, seed: 'int | None' = None, subset: 'Any' = None, absorb: 'Any' = None, strata: 'Any' = None) -> "'Bootstrap'"
```

**`Bootstrap.fit`**

```python
Bootstrap.fit(self, *, replicate_precision: "Literal['double', 'stata']" = 'double', level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Bootstrap.from_formula('y ~ x1 + x2', base, reps=100, seed=1).fit().bse
```

**输出**

```text
Intercept    0.066543
x1           0.076657
x2           0.068880
Name: bse, dtype: float64
```

**注意:** Stata 的随机数生成器不是 numpy 的，因此逐重复一致在构造上就不可能；可比的只有点估计与标准误的量级，`e(note)` 就在结果里写明了这一点。

### `Jackknife`

**Stata 指令:** `jackknife: regress y x1 x2`

逐一删除刀切法，对应 Stata 的 `jackknife`。N 个观测依次被剔除、估计量重拟合 N 次；默认使用伪值形式组合各重复，`fit(mse=True)` 则改用 Stata 更简单的 `(N-1)/N` 形式。`e(note)` 记录实际用了哪一种。Stata 的 `jackknife` 不论系数个数多少都报告 `e(df_r) = N - 1`，本实现同样如此。

**签名**

```python
ws.Jackknife(frame: 'pd.DataFrame', response: 'np.ndarray', design: 'np.ndarray', param_names: 'Sequence[str]', *, estimator: 'str') -> 'None'
```

**`Jackknife.from_formula`**

```python
Jackknife.from_formula(formula: 'str', data: 'pd.DataFrame', *, estimator: 'str' = 'regress', subset: 'Any' = None, absorb: 'Any' = None) -> "'Jackknife'"
```

**`Jackknife.fit`**

```python
Jackknife.fit(self, *, mse: 'bool' = False, replicate_precision: "Literal['double', 'stata']" = 'double', level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Jackknife.from_formula('y ~ x1 + x2', base).fit().bse
```

**输出**

```text
Intercept    0.074965
x1           0.071961
x2           0.072703
Name: bse, dtype: float64
```

**注意:** 刀切法不含随机数，因此被要求达到比自助法严格得多的标准——但回归方差与 Stata 仍有约 7e-6 的相对差距。这个差距是被诊断出来的而不是调出来的：缩放因子是对的，差异出在第六位之后的逐点剔除估计上，与 Stata 使用 Sherman-Morrison 更新而非重新拟合相符。`e(expected_gap)` 写明了这一点，免得有人再去追。

### `Permute`

**Stata 指令:** `permute x1, reps(200): regress y x1 x2`

置换检验，对应 Stata 的 `permute`。指定的回归元取值被随机打乱 `reps` 次，每次重新估计模型，p 值是置换统计量绝对值不低于观测值的比例——按 `(count + 1) / (reps + 1)` 计算，这也是它永远不可能恰好为零的原因。`e(permuted)` 给出被打乱的变量名，`e(pvalue_permuted)` 携带 p 值。

**签名**

```python
ws.Permute(*args: 'Any', permuted_column: 'int' = 0, **kwargs: 'Any') -> 'None'
```

**`Permute.from_formula`**

```python
Permute.from_formula(formula: 'str', data: 'pd.DataFrame', *, permute: 'str', reps: 'int' = 200, seed: 'int | None' = None, subset: 'Any' = None, strata: 'Any' = None, enumerate: 'bool' = False, standardize: 'bool' = False) -> "'Permute'"
```

**`Permute.fit`**

```python
Permute.fit(self, *, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Permute.from_formula('y ~ x1 + x2', base, permute='x1', reps=200, seed=1).fit().e['pvalue_permuted']
```

**输出**

```text
0.0
```

**注意:** 报告的协方差是解析的 OLS 协方差，而不是基于置换的估计：`permute` 产出的是 p 值，不是 VCE。`permute=` 必须写出公式中真实存在的回归元，否则 `ConsistencyError` 会列出实际可用的回归元。随机流不是 Stata 的，因此只有 p 值的量级可比。


## 后估计函数

### `testnl`

**Stata 指令:** `testnl exp(_b[x1]) = 2`

对一个或多个非线性约束做 Wald 检验（Stata `testnl`）。表达式按固定白名单解析——`_b[名称]`、七个函数 `exp`、`log`、`sqrt`、`sin`、`cos`、`logit`、`invlogit` 以及算术运算——从不交给 `eval`，因此 `__import__('os')` 这类文本会在校验阶段失败而不是被执行。裸表达式对零检验；以逗号或空白分隔的多个约束（包括 Stata 的成组写法 `(a = 0) (b = 0)`）联合检验。统计量为 chi2(q)，q 是约束个数，与 `[R] testnl` 一致；可调用为 `result.testnl(表达式)` 或 `ws.testnl(result, 表达式)`。

**签名**

```python
ws.testnl(result: 'Any', expression: 'str', *, df: 'float | None' = None, mtest: 'str | None' = None) -> 'Any'
```

**示例**

```python
ws.testnl(ws.Logit.from_formula('yb ~ x1 + x2', base).fit(), 'exp(_b[x1]) = 2')
```

**输出**

```text

 ( 1)  exp(_b[x1]) = 2

       chi2(  1) =    1.36
            Prob > chi2 =    0.2437
```

**注意:** 进入方差的导数用中心差分，步长为 `1e-6 * max(1, |b_j|)`。因此线性约束与 `lincom` 完全一致，只有真正非线性的函数才是近似值。

### `lrtest`

**Stata 指令:** `lrtest unrestricted restricted`

对嵌套模型对做似然比检验（Stata `lrtest`）：`LR = 2(ll_非受限 - ll_受限)`，按参数个数之差服从 chi2 分布。两个拟合必须基于同一样本；参数个数相等时抛出 `ConsistencyError`——即 Stata 的 `r(498)`——因为 chi2(0) 是点质量分布，报 `p = 1` 会把一个 Stata 报错变成一次成功的命令。参数个数不同但并不嵌套的模型对仍会得到统计量，该值通常为负，此时照实报告并给出警告，而不是截断为零。可调用为 `ws.lrtest(非受限, 受限)` 或 `非受限.lrtest(受限)`。

**签名**

```python
ws.lrtest(unrestricted: 'Any', restricted: 'Any', *, df: 'float | None' = None, show_stats: 'bool' = False) -> 'LRTestResults'
```

**示例**

```python
full = ws.Logit.from_formula('yb ~ x1 + x2 + x3', base).fit()
full.lrtest(ws.Logit.from_formula('yb ~ x1 + x2', base).fit())
```

**输出**

```text
Likelihood-ratio test
Assumption: logit nested within logit
LR chi2(1) = 6.72
Prob > chi2 = 0.0095
```

**注意:** 是否嵌套仅由参数**个数**判定，与 Stata 的判定方式一致。系数名称不匹配只作为警告而非拒绝，因为 Stata 无论如何都会算出统计量。

### `hausman`

**Stata 指令:** `hausman fe re`

检验有效估计量一致性的 Hausman 设定检验（Stata `hausman`）。一致但非有效的拟合（如 `xtreg, fe`）在前，有效拟合（如 `xtreg, re`）在后，统计量为共同系数上的 `(b_c - b_e)'[V_c - V_e]^-1(b_c - b_e)`。除非 `constant=True`，常数项不参与比较，因为组内变换后的截距与 GLS 截距估计的是不同的总体量；`constant=True` 对应 Stata 的 `hausman ..., constant`。可调用为 `ws.hausman(一致, 有效)` 或 `一致.hausman(有效, constant=True)`。

**签名**

```python
ws.hausman(consistent: 'Any', efficient: 'Any', *, constant: 'bool' = False, sigmamore: 'bool' = False, sigmaless: 'bool' = False, skipeqs: 'Sequence[str] | None' = None, alleqs: 'bool' = False, df: 'int | None' = None, df_override: 'int | None' = None, equations: 'str | Sequence[Any] | None' = None) -> 'HausmanResults'
```

**示例**

```python
fe = ws.PanelRegressFE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit()
re = ws.PanelRegressRE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit()
ws.hausman(fe, re)
```

**输出**

```text

                 ---- Coefficients ----
             |      (b)          (B)            (b-B)     sqrt(diag(V_b-V_B))
             |       fe           re         Difference       Std. err.
-------------+----------------------------------------------------------------
          x1 |    .7088762     .7277599       -.0188837         .016279
          x2 |   -.1092899     -.119745        .0104551        .0225716
------------------------------------------------------------------------------
                          b = Consistent under H0 and Ha; obtained from xtreg.
           B = Inconsistent under Ha, efficient under H0; obtained from xtreg.

Test of H0: Difference in coefficients not systematic

    chi2(2) = (b-B)'[(V_b-V_B)^(-1)](b-B)
            =   1.60
Prob > chi2 = 0.4501
```

**注意:** 当 `V_c - V_e` 非正定时，用伪逆求逆并把统计量取 0 作为下限，而 Stata 会打印它算出的负值。`df`、`p` 与警告仍然一致；不同的只是这个无法解释的统计量的符号，因为伪逆因舍入经常给出约 `-1e-18` 的结果。

### `contrast`

**Stata 指令:** `contrast r.treat`

对因子变量估计均值做方差分析式对比（Stata `contrast`）。`term` 是该因子在设计矩阵中的前缀（`'C(g)'` 或 `'g'`），按数据变量匹配，因此 `'C(g)'` 也能找到用 `C(g, base='a')` 拟合出的列。`method='r'` 把各水平与参照水平比较，`'g'` 与未加权总均值比较（L 行），`'a'` 比较相邻水平；其他取值抛出 `UnsupportedError`，不会静默退回某个默认值。返回每个对比一个 `LincomResult`，按水平顺序排列；可调用为 `ws.contrast(result, term, method)` 或 `result.contrast(term, method)`。

**签名**

```python
ws.contrast(result: 'Any', term: 'str', method: 'str' = 'r', *, level: 'float' = 0.95, nowald: 'bool' = False) -> 'list[LincomResults]'
```

**示例**

```python
ws.contrast(ws.Regress.from_formula('y ~ x1 + C(treat)', base).fit(), 'C(treat)')[0]
```

**输出**

```text

 ( 1)  C(treat)[T.1] - base(treat[0])

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
      1 vs 0 |   .3762187   .1705568     2.21   0.029     .0398673    .7125702
------------------------------------------------------------------------------
```

### `pairwise_compare`

**Stata 指令:** `pwcompare g`

因子变量各水平之间的全部两两差异（Stata `pairwise_compare`）。当 j > i 时第 (i, j) 行报告 `水平_j - 水平_i`，因此 L 个水平按此顺序给出 L*(L-1)/2 行；由于返回值是列表，示例取其中第一个。`adjust` 只接受 `None`——即 Stata 的 `adjust(none)`——因为所有真正的多重比较校正都未实现，传入其他值会抛出 `UnsupportedError`，而不是把校正悄悄丢掉。可调用为 `ws.pairwise_compare(result, term)` 或 `result.pairwise_compare(term)`。

**签名**

```python
ws.pairwise_compare(result: 'Any', term: 'str', *, level: 'float' = 0.95, adjust: 'str | None' = None) -> 'Any'
```

**示例**

```python
d = base.assign(g=pd.cut(base['x3'], 3, labels=['lo', 'mid', 'hi']))
ws.pairwise_compare(ws.Regress.from_formula('y ~ x1 + C(g)', d).fit(), 'C(g)')[0]
```

**输出**

```text

 ( 1)  C(g)[T.mid] - base(g[lo])

------------------------------------------------------------------------------
             | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
   mid vs lo |   .0508092   .2187468     0.23   0.817    -.3805904    .4822089
------------------------------------------------------------------------------
```

### `nlcom`

**Stata 指令:** `nlcom exp(_b[x1])`

用 delta 方法给出系数非线性函数的点估计、标准误与置信区间（Stata `nlcom`）：`Var(g(b)) = G V G'`，G 为在估计值处取的雅可比矩阵。表达式语言为 `_b[名称]`、算术运算与白名单中的七个函数；返回值与 `lincom` 是同一个 `LincomResult` 容器，下游代码无需特判；`eform=True` 报告 `exp(g(b))` 并对区间取指数。可调用为 `ws.nlcom(result, 表达式)` 或 `result.nlcom(表达式)`。

**签名**

```python
ws.nlcom(result: 'Any', expression: 'str', *, level: 'float' = 0.95, eform: 'bool' = False, df: 'float | None' = None) -> 'LincomResults'
```

**示例**

```python
ws.nlcom(ws.Logit.from_formula('yb ~ x1 + x2', base).fit(), 'exp(_b[x1])')
```

**输出**

```text

 ( 1)  exp(_b[x1])

------------------------------------------------------------------------------
          yb | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _nl_1 |   1.697737   .2592614     6.55   0.000     1.189595     2.20588
------------------------------------------------------------------------------
```

**注意:** 与 Stata 的已知差异：推断沿用模型自身的分布——`regress` 之后用 t 与 `e(df_r)`，z 模型之后用正态——而 Stata 即使在 `regress` 之后也用 z 与正态区间打印 `nlcom`。点估计与标准误是一致的；Stata 的精确区间可由 `std_err` 重新算出。

### `margins`

**Stata 指令:** `margins, dydx(x1) at(x2=0)`

边际效应与预测边际。支持 Stata 的 `dydx`、`eyex`、`dyex`、`eydx` 四种导数形式，以及 `at()` 固定协变量、`over()` 分组。拟合离散选择模型后在响应尺度上求导，这与 Stata `margins` 一致——线性指数上的导数会是另一个量。

**签名**

```python
ws.margins(result: 'Any', *, dydx: 'Sequence[str] | str | None' = None, eyex: 'Sequence[str] | str | None' = None, dyex: 'Sequence[str] | str | None' = None, eydx: 'Sequence[str] | str | None' = None, at: 'Mapping[str, Any] | None' = None, atmeans: 'bool' = False, over: 'str | None' = None, exog: 'np.ndarray | None' = None, param_names: 'Sequence[str] | None' = None, expression: 'str | None' = None, vce: 'str | None' = None, level: 'float' = 0.95, df: 'float | None' = None, predict_kind: 'str | None' = None, factor_vars: 'Sequence[str] | None' = None, outcome: 'int | None' = None, asbalanced: 'bool' = False, within: 'Any' = None, subpop: 'Any' = None, nose: 'bool' = False, noesample: 'bool' = False, noatlegend: 'bool' = False, noweights: 'bool' = False, chainrule: 'bool | None' = None, nochainrule: 'bool | None' = None, estimtolerance: 'float | None' = None, noestimcheck: 'bool | None' = None) -> 'list[MarginsResults] | MarginsResults'
```

**示例**

```python
ws.margins(ws.Logit.from_formula('yb ~ x1 + x2', base).fit(), dydx='x1', at={'x2': 0.0})
```

**输出**

```text

Conditional marginal effects                               Number of obs = 200
Model VCE: OIM

Expression: Pr(yb), predict()
dy/dx wrt:  x1
At: x2 = 0

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .1229425   .0311677     3.94   0.000      .061855      .18403
------------------------------------------------------------------------------
```

**注意:** `margins` 可用哪些预测类型由命令自身通过 `e(marginsok)`/`e(marginsnotok)` 声明；被命令禁止的类型会被拒绝，而不是静默计算。

### `estat_classification`

**Stata 指令:** `estat classification`

`logit`/`probit` 之后 Stata 打印的 2x2 分类表（Stata `estat classification`），把预测概率按 `cutoff` 阈值化（默认 0.5，即 Stata 的 `cutoff()`）。正类为结果非零，百分比采用 Stata 的 0-100 尺度。`to_dict()` 返回 `r()` 名称 `P_corr`、`P_p1`、`P_n0`、`P_p0`、`P_n1`、`P_1p`、`P_0n`、`P_0p`、`P_1n`。可调用为 `ws.estat_classification(result)` 或 `result.estat_classification()`。

**签名**

```python
ws.estat_classification(result: 'Any', *, cutoff: 'float' = 0.5, y: 'Any' = None, probabilities: 'Any' = None, all: 'bool' = False) -> 'ClassificationResults'
```

**示例**

```python
ws.estat_classification(ws.Logit.from_formula('yb ~ x1 + x2', base).fit())
```

**输出**

```text

Logistic model for yb

              -------- True --------
Classified |         D            ~D  |      Total
-----------+--------------------------+-----------
     +     |        76            44  |        120
     -     |        32            48  |         80
-----------+--------------------------+-----------
   Total   |       108            92  |        200

Classified + if predicted Pr(D) >= .5
True D defined as yb != 0
--------------------------------------------------
Sensitivity                     Pr( +| D)   70.37%
Specificity                     Pr( -|~D)   52.17%
Positive predictive value       Pr( D| +)   63.33%
Negative predictive value       Pr(~D| -)   60.00%
--------------------------------------------------
False + rate for true ~D        Pr( +|~D)   47.83%
False - rate for true D         Pr( -| D)   29.63%
False + rate for classified +   Pr(~D| +)   36.67%
False - rate for classified -   Pr( D| -)   40.00%
--------------------------------------------------
Correctly classified                        62.00%
--------------------------------------------------
```

**注意:** `cutoff` 超出 [0, 1] 或响应变量非二值时抛出 `ValueError`；对 Stata 不会转发该子命令的模型抛出 `NotImplementedError`，而不是为一个根本不存在的命令造出一张表。

### `estat_endogenous`

**Stata 指令:** `estat endogenous`

工具变量拟合之后的内生性检验（Stata `estat endogenous`）。返回哪一种检验取决于 VCE：未调整 VCE 给出 Durbin 与 Wu-Hausman 统计量，稳健 VCE 给出稳健得分检验，HAC VCE 给出 HAC 得分检验，聚类 VCE 给出基于回归的 F（`regF`），这也是 Stata 在那种情形下唯一报告的检验。`lags` 是 HAC 截断阶数，HAC VCE 下默认为 1，其余情形一律拒绝。LIML 与 GMM 拟合会以各自的理由被拒绝——Stata 只分派 2SLS 与 GMM，而 GMM 分支报告的是受约束重估得到的 `C` 统计量，本包未实现。可调用为 `ws.estat_endogenous(result)` 或 `result.estat_endogenous()`。

**签名**

```python
ws.estat_endogenous(result: 'Any', *, lags: 'int | None' = None, forcenonrobust: 'bool' = False) -> 'Any'
```

**示例**

```python
ws.estat_endogenous(ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3]', base).fit())
```

**输出**

```text

  Tests of endogeneity
  H0: Variables are exogenous

  Durbin (score) chi2(1)          =  1.64391  (p = 0.1998)
  Wu-Hausman F(1,196)             =  1.62438  (p = 0.2040)
```

**注意:** 非 IV 结果、GMM 拟合，以及理由不同的 LIML 拟合，都会抛出 `NotImplementedError`；在非 HAC VCE 上给 `lags` 则抛出 `ValueError`（`lags() only valid with models with HAC VCEs`）。

### `estat_firststage`

**Stata 指令:** `estat firststage`

工具变量的一阶段诊断（Stata `estat firststage`）。对每个内生回归元，报告其对外生变量回归的 R² 与调整 R²、被排除工具变量的偏 R²，以及这些工具变量的联合 F。内生回归元多于一个时，报告会切换为 Shea 偏 R²，除非给出 `all=True`；`forcenonrobust=True` 使得在稳健 VCE 下仍报告最小特征值统计量及其临界值。可调用为 `ws.estat_first_stage(result)` 或 `result.estat_first_stage()`。

**签名**

```python
ws.estat_firststage(result: 'Any', *, all: 'bool' = False, forcenonrobust: 'bool' = False) -> 'FirstStageResults'
```

**示例**

```python
ws.estat_first_stage(ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3]', base).fit())
```

**输出**

```text

  First-stage regression summary statistics
  --------------------------------------------------------------------------
               |            Adjusted      Partial
      Variable |   R-sq.       R-sq.        R-sq.      F(1,197)   Prob > F
  -------------+------------------------------------------------------------
            x2 |  0.0008     -0.0093       0.0008      0.159849    0.6897
  --------------------------------------------------------------------------


  Minimum eigenvalue statistic = 0.159849    

  Critical Values                      # of endogenous regressors:    1
  H0: Instruments are weak             # of excluded instruments:     1
  ---------------------------------------------------------------------
                                     |    5%     10%     20%     30%
  2SLS relative bias                 |         (not available)
  -----------------------------------+---------------------------------
                                     |   10%     15%     20%     25%
  2SLS size of nominal 5% Wald test  |  16.38    8.96    6.66    5.53
  LIML size of nominal 5% Wald test  |  16.38    8.96    6.66    5.53
  ---------------------------------------------------------------------
```

**注意:** 未给出 `forcenonrobust` 时，稳健 VCE 下会抑制特征值统计量，因为其临界值假定误差独立同分布且服从正态。

### `estat_gof`

**Stata 指令:** `estat gof`

Poisson 拟合优度检验（Stata `estat gof`）：偏差（deviance）与 Pearson 卡方统计量，自由度均为 `N - df_m - 1`，按 Stata 的两块表格打印。它只对 `poisson` 存在——Stata 的 `nbreg` 不设 `e(estat_cmd)`，因此负二项拟合之后没有 `estat gof`，此处抛出 `NotImplementedError` 而不是凭空造一个。`to_dict()` 返回 `chi2_d`、`chi2_p`、`df`、`p_d`、`p_p`。可调用为 `ws.estat_gof(result)` 或 `result.estat_gof()`。

**签名**

```python
ws.estat_gof(result: 'Any', *, y: 'Any' = None, mu: 'Any' = None, group: 'int | None' = None) -> "'GofResult | LfitResult'"
```

**示例**

```python
ws.estat_gof(ws.Poisson.from_formula('ycnt ~ x1 + x2', base).fit())
```

**输出**

```text

Deviance goodness-of-fit           =   227.199
Prob > chi2(197)                   =    0.0690

Pearson goodness-of-fit            =   187.533
Prob > chi2(197)                   =    0.6740
```

**注意:** `y` 与 `mu` 默认取结果中保留的响应值与拟合均值；当结果未保留可用的残差时请显式传入。

### `estat_hettest`

**Stata 指令:** `estat hettest`

Breusch-Pagan / Cook-Weisberg 异方差检验（Stata `estat hettest`）。省略 `variables` 时，辅助回归是标准化残差平方对**拟合值**的回归——这正是 `hettest.ado:110-115` 在没有变量列表时的行为，它与 `rhs=True`（对 `e(b)` 全部回归元回归）**不是**同一个检验（`regress mpg weight foreign` 上分别为 chi2(1)=7.89 与 chi2(2)=24.17）。`variables` 优先按原始数据变量名解析（`'rep78'` 就是原始 1-5 那一列，自由度 1），否则按设计矩阵列名解析（`'foreign[T.Foreign]'`）。**默认**统计量是该辅助回归的 `e(mss)/2`，而不是 `N*R2`；`method='iid'` 给出 `N*R2`，`method='fstat'` 给出辅助回归的 F。估计权重会被辅助回归复用，因此 `fweight`/`iweight` 的 `e(N)` 是 `sum(w)`。稳健或聚类 VCE、pweight 数据以及 `noconstant` 拟合都会被拒绝，与 `hettest.ado` 一致。全部统计量已对照 StataNow 19.5 的实际输出验证。可调用为 `ws.estat_heteroskedasticity_test(result)` 或 `result.estat_heteroskedasticity_test()`。

**签名**

```python
ws.estat_hettest(result: 'Any', *, method: 'str' = 'normal', variables: 'Sequence[str] | None' = None, rhs: 'bool' = False, mtest: 'str | None' = None) -> 'Any'
```

**示例**

```python
ws.estat_heteroskedasticity_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Breusch–Pagan/Cook–Weisberg test for heteroskedasticity 
Assumption: Normal error terms
Variable: Fitted values of y

H0: Constant variance

    chi2(1) =   0.27
Prob > chi2 = 0.6006
```

**注意:** `normal` 与 `iid`/`fstat` 组合会被拒绝，与 Stata 的 `opts_exclusive` 一致。`mtest()` 要求辅助回归有多个回归元：`hettest.ado:126-128` 在只有一个回归元时会静默丢弃它，因此无变量列表的调用只返回联合检验。

### `estat_ic`

**Stata 指令:** `estat ic`

单个已拟合模型的信息准则。依据 `estimates.ado:985-1002`，由对数似然与参数个数计算 AIC 与 BIC 并打印。与 `e(aic)` 宏不同——若干命令根本不存该宏，而 `regress` 存的还在另一个尺度上——本函数才是与 Stata `estat ic` 输出一致的入口。

**签名**

```python
ws.estat_ic(result: 'Any', *, n: 'float | None' = None, df: 'float | None' = None, aiccorrected: 'bool' = False, aicconsistent: 'bool' = False, all: 'bool' = False) -> 'IcResults'
```

**示例**

```python
ws.estat_ic(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        200  -357.2327  -291.7997       3   589.5994   599.4944
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

**注意:** `regress` 不存 `e(aic)`；本函数按需计算，因此在那里同样可用。

### `estat_imtest`

**Stata 指令:** `estat imtest, white`

`regress` 之后 Cameron & Trivedi 的信息矩阵检验（Stata `estat imtest`）：把得分检验分解为异方差、偏度、峰度三个分量以及总和。`white=True` 另外计算 White 的原始检验，即单独报告的异方差分量。权重与 `cluster()` 会被拒绝，因为 `imtest.ado` 也拒绝它们——否则统计量会由未加权的残差几何算出，含义已经不同——非 `regress` 结果抛出 `NotImplementedError`。可调用为 `ws.estat_information_matrix_test(result)` 或 `result.estat_information_matrix_test()`。

**签名**

```python
ws.estat_imtest(result: 'Any', *, white: 'bool' = False, design: 'Any' = None) -> 'ImTestResults'
```

**示例**

```python
ws.estat_information_matrix_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), white=True)
```

**输出**

```text

White's test
H0: Homoskedasticity
Ha: Unrestricted heteroskedasticity

    chi2(5) =   0.85
Prob > chi2 = 0.9737

Cameron & Trivedi's decomposition of IM-test

--------------------------------------------------
              Source |       chi2     df         p
---------------------+----------------------------
  Heteroskedasticity |       0.85      5    0.9737
            Skewness |       1.19      2    0.5526
            Kurtosis |       2.04      1    0.1535
---------------------+----------------------------
               Total |       4.07      8    0.8503
--------------------------------------------------
```

### `estat_overid`

**Stata 指令:** `estat overid`

工具变量拟合之后的过度识别约束检验（Stata `estat overid`）。对 2SLS 与 LIML 报告 Sargan 及其有限样本 Basmann 变体，`N*(1 - rss_aux/rss_main)`，其中辅助回归是 IV 残差对**全部**工具变量回归——包含外生变量与被排除工具变量——若改用辅助回归的残差平方和作分母，得到的统计量没有分布。对 GMM 返回 `e(J)` 中的 Hansen J，因为 Sargan 假定同方差而 J 不假定。恰好识别模型、聚类 VCE，以及在非 HAC 拟合上给 `lags` 都会被拒绝。可调用为 `ws.estat_overidentification(result)` 或 `result.estat_overidentification()`。

**签名**

```python
ws.estat_overid(result: 'Any', *, lags: 'int | None' = None, forcenonrobust: 'bool' = False, forceweights: 'bool' = False) -> 'OverIdResults'
```

**示例**

```python
ws.estat_overidentification(ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3 + lo]', base).fit())
```

**输出**

```text

  Tests of overidentifying restrictions:

  Sargan (score) chi2(1) =  .141587  (p = 0.7067)
  Basmann chi2(1)        =  .138854  (p = 0.7094)
```

**注意:** `lags` 是 HAC 预白化截断阶数，HAC VCE 下默认为 1，否则为 0；Stata 拒绝负值，本实现同样拒绝。

### `estat_ovtest`

**Stata 指令:** `estat ovtest`

Ramsey 的 RESET 遗漏变量检验（Stata `estat ovtest`）。默认的辅助回归加入**重标度到 [0, 1]** 的拟合值的二、三、四次幂；重标度并非装饰——量级上百的拟合值的四次幂会让辅助设计矩阵病态，去掉它会改变统计量。检验是这三个新增项的联合 F。`rhs=True` 走 Stata 的另一条路径，改用右端变量的幂，其中示性变量只贡献自身水平。可调用为 `ws.estat_omitted_variables_test(result)` 或 `result.estat_omitted_variables_test()`。 **不带常数项**的拟合两条路径都会拒绝：`ovtest.ado:7` 第一行就是 `_isfit cons anovaok`，所以 `reg y x1 x2, noconstant` 后跑 `estat ovtest`，Stata 答 `not appropriate after regress, nocons`（r(301)）。这是先决条件而非选项检查，漏掉它很危险：未加守卫的默认路径曾对一个 Stata 根本不肯检验的拟合返回 `F(3, 195) = 64.86, p = 3.9e-29`。（`estat imtest` 反而接受 `noconstant` 拟合，所以这条规则只属于以常数项为前提的那些检验。） 当辅助设计阵中存在两列方向完全相同时——即某个回归量恰是另一个的精确多项式，例如 `exper2 = exper^2` 与 `exper` 并列——`df` 取决于列的扫掠顺序。`OvTestResult.ambiguous` 会标出这一点，打印的块里也有一行 warning。Stata 在扫掠前会在内部决定这个顺序，而该选择既取决于数值，也取决于变量的**存储精度**：同一份数据上，六个幂次是 `float` 还是 `double` 取决于它们来自 `.dta` 文件还是在内存中生成，`recast double` 就让 Stata 的答案从 `df = 8` 变成 `df = 7`，F 从 3525.13 变成 1.06。给定一份固定数据，Stata 是确定性的——连续 6 次运行输出完全相同——但它丢哪一列无法仅从设计阵推断。把内部重排关掉（`set tol r 0`）后，Stata 的输出与本包完全一致。

**签名**

```python
ws.estat_ovtest(result: 'Any', *, rhs: 'bool' = False) -> 'OvTestResults'
```

**示例**

```python
ws.estat_omitted_variables_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), rhs=True)
```

**输出**

```text

Ramsey RESET test for omitted variables
Omitted: Powers of independent variables

H0: Model has no omitted variables

F(6, 191) =   1.28
 Prob > F = 0.2694
```

### `estat_summarize`

**Stata 指令:** `estat summarize`

对估计样本逐变量给出描述统计（Stata `estat summarize`）：响应变量与所报回归元（或给定的 `variables`）的 Obs、Mean、Std. dev.、Min 与 Max。只有 `fweight` 会改变报告的 Obs，与 `estat_summ.ado` 一致；`aweight`、`pweight` 与 `iweight` 不会。数据默认取保留的 `model_data`，因此对未保留数据的估计量必须用 `data=` 传入；`cluster=` 会加上 Stata 的每簇观测数区块。可调用为 `ws.estat_summarize(result)` 或 `result.estat_summarize()`。

**签名**

```python
ws.estat_summarize(result: 'Any', *, data: 'pd.DataFrame | None' = None, variables: 'Sequence[str] | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None, cluster: 'Any' = None, cluster_name: 'str' = '', noweights: 'bool' = False, noheader: 'bool' = False, labels: 'Mapping[str, str] | None' = None, equation: 'bool' = False) -> 'SummarizeResults'
```

**示例**

```python
ws.estat_summarize(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), variables=['y', 'x1'])
```

**输出**

```text

  Estimation sample regress                Number of obs =        200

  -------------------------------------------------------------------
      Variable |         Mean      Std. dev.         Min          Max
  -------------+-----------------------------------------------------
             y |     1.020667      1.447346    -2.752204     4.881985
            x1 |     .0573402      1.025868    -2.832134     3.278208
  -------------------------------------------------------------------
```

### `estat_vce`

**Stata 指令:** `estat vce, correlation`

Stata 的 `estat vce`：呈现系数协方差矩阵；`correlation=True` 时呈现系数相关矩阵，并把对角线按 Stata 的打印方式置零（不显示变量与自身的相关）。两者都是对 `cov_params()` 的纯呈现——不做任何重算——且只打印下三角。`to_frame()` 返回完整的对称矩阵 DataFrame。可调用为 `ws.estat_vce(result)` 或 `result.estat_vce(correlation=True)`。

**签名**

```python
ws.estat_vce(result: 'Any', *, correlation: 'bool' = False, equation: 'Any' = None, block: 'bool' = False, diag: 'bool' = False, format: 'str | None' = None) -> 'VceMatrix'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().estat_vce(correlation=True)
```

**输出**

```text

Correlation matrix of coefficients

        e(V) |         x1          x2       _cons 
-------------+-----------------------------------
          x1 |          0                         
          x2 |  .00379118           0             
       _cons | -.05607434  -.06408771           0
```

### `estat_vif`

**Stata 指令:** `estat vif`

方差膨胀因子（Stata `estat vif`）：对每个回归元，其对其余回归元的辅助回归给出 `VIF = 1/(1 - R2)`，其倒数即容忍度，另外报告 VIF 的算术平均。`uncentered=True` 在辅助回归中追加常数项，对无常数项的模型必须如此，与 `vif.ado` 的拒绝条件对应；`nosort=True` 保持模型自身的回归元顺序而不按 VIF 排序。非线性模型抛出 `NotImplementedError`，因为辅助回归在构造上就是普通最小二乘。可调用为 `ws.estat_vif(result)` 或 `result.estat_vif()`。

**签名**

```python
ws.estat_vif(result: 'Any', *, uncentered: 'bool' = False, nosort: 'bool' = False) -> 'VifResults'
```

**示例**

```python
ws.estat_vif(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

    Variable |       VIF       1/VIF  
-------------+----------------------
          x1 |      1.00    0.999986
          x2 |      1.00    0.999986
-------------+----------------------
    Mean VIF |      1.00
```

### `estat_auc`

**Stata 指令:** `estat auc`

`logit` 或 `probit` 之后的 ROC 曲线下面积（Stata `estat auc`，`logit_estat.ado` 把它转给 `lroc, nograph`）。计算方式为 Mann-Whitney U 统计量除以两组样本量之积，并使用平均秩，这与 `lroc` 按不同预测概率迭代的做法对并列预测值的处理一致——因此两者完全相等，而不只是在预测值互不相同时相等。`to_dict()` 给出 `r(area)` 与 `r(N)`；`str(...)` 打印 Stata 的那一行说明。可调用为 `result.estat_auc()`，或模块函数 `westata.postestimation.auc.estat_auc(result)`——与其他 `estat_*` 命令不同，它没有被重新导出到顶层 `ws` 命名空间。

**签名**

```python
ws.estat_auc(result: 'Any', *, all: 'bool' = False, beta: 'Any' = None, outcome: 'Any' = None) -> 'AucResults'
```

**示例**

```python
ws.Logit.from_formula('yb ~ x1 + x2', base).fit().estat_auc()
```

**输出**

```text
Area under ROC curve = 0.6435
```

**注意:** 只接受 `logit`/`probit` 结果：`ologit` 不设 `e(estat_cmd)`，没有该子命令。

### `estat_esize`

**Stata 指令:** `estat esize`

线性模型的效应量（Stata `estat esize`）：默认给出 eta 平方，也就是 R 平方；`epsilon=True` 给出 epsilon 平方，`omega=True` 给出 omega 平方，这两个调整 R 平方的类比只在分母上不同，omega 多加上一个 `MS_error`，因此更小、在零效应下也不那么负。两个选项互斥，由 `esize.ado` 的 `opts_exclusive` 强制；只有 eta 平方有区间定义，来自非中心 F 分布。只服务 `regress`/`areg`/`anova` 拟合。请用 `result.estat_effect_size()` 或 `westata.postestimation.esize.estat_esize(result)`；与 `estat auc` 一样，它没有被重新导出到顶层 `ws` 命名空间。

**签名**

```python
ws.estat_esize(result: 'Any', *, epsilon: 'bool' = False, omega: 'bool' = False, level: 'float' = 0.95) -> 'EffectSizeResults'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().estat_esize()
```

**输出**

```text

Effect sizes for linear models

         Eta-squared   [ 2.5% Conf. Interval]
            0.480210       0.379815     0.555658
```

**注意:** `to_dict()` 只返回实际算出的那个估计（`eta2`、`epsilon2` 或 `omega2`），调用方检查键名即可知道命令产出的是哪一个。epsilon 与 omega 没有区间，因为帮助文件并未记载。

### `estat_moran`

**Stata 指令:** `estat moran, errorlag(W)`

`regress` 之后对残差的空间相关做 Moran 检验（Stata `estat moran`）。必须提供空间权重矩阵——`errorlag=`（或其 Python 别名 `weights=`），重复给出时相加成一个滞后算子——因为本包没有 `spmatrix` 工具链。统计量是标准的随机化假设下的 Moran's I：`I = (n/S0)(e'We)/(e'e)`，`E[I] = -1/(n-1)`，方差由权重的一、二阶矩与残差峰度推出，并以 chi2 = z^2、单自由度报告。可调用为 `result.estat_moran(W)`，或模块函数 `westata.postestimation.moran.estat_moran(result, W)`；它没有被重新导出到 `ws` 中。

**签名**

```python
ws.estat_moran(result: 'Any', errorlag: 'Any' = None, *, weights: 'Any' = None) -> 'MoranResults'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
W = (np.abs(np.subtract.outer(base['year'].to_numpy(), base['year'].to_numpy())) == 1).astype(float)
r.estat_moran(weights=W)
```

**输出**

```text

Moran test for spatial dependence
H0: error terms are independent
Ha: error terms are spatially correlated

  chi2(1)      =    7.1149
  Prob > chi2   =    0.0076

  Moran's I     = -0.031262
  E[I]          = -0.005025
  z             =   -2.6674
```

**注意:** Stata 在这里的算术在编译型 builtin 中，帮助文件里也没有对应的“方法与公式”一节，因此其中的 `r(chi2)` 无法凭本地证据复现。此处报告的是随机化假设下的标准 Moran 检验；对“无空间相关”这一原假设 p 值是精确的，但可能与 Stata 的数值不同。

### `estat_mundlak`

**Stata 指令:** `estat mundlak`

`xtreg` 之后的 Mundlak 设定检验（Stata `estat mundlak`）：把回归元的组内均值加入随机效应方程并联合检验其为零，因为这些均值正是承载不可观测效应与 `x` 之间相关性的载体；拒绝意味着随机效应估计量不一致。只接受 `xtreg, re`/`cre`/`fe`。必须传入 `entity=`（若原拟合用了 `time=` 也要传），因为拟合结果只保留了编码后的组标签，并不保留增广重估所需的列名。可通过 `result.estat_mundlak(entity='firm', time='year')` 调用，也可用 `westata.postestimation.mundlak.estat_mundlak(result, entity=..., time=...)`。

**签名**

```python
ws.estat_mundlak(result: 'Any', *, storer: 'Any' = None, entity: 'str | None' = None, time: 'str | None' = None) -> 'MundlakResults'
```

**示例**

```python
re = ws.PanelRegressRE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit()
re.estat_mundlak(entity='firm', time='year')
```

**输出**

```text

Mundlak specification test
H0: x1, x2 jointly zero (nu uncorrelated with x)

  chi2(2) =    1.6529
  Prob > chi2 =    0.4376
```

**注意:** 系数与标准误来自对增广方程的重新估计，而非原拟合，因此该检验不是 Hausman 统计量的重新标度。

### `estat_szroeter`

**Stata 指令:** `estat szroeter x1 x2`

Szroeter 的秩异方差检验（Stata `estat szroeter`），每个变量一个 chi2(1)：先对该变量取秩，再看残差平方是否集中在高秩或低秩，也就是方差是否随它单调变化。必须给出 `variables` 或 `rhs=True`——给出 `rhs` 时检验模型自身的回归元——单个变量返回一个 `SzroeterResult`，多个变量返回一张表。`mtest` 接受 `bonferroni`、`holm`、`sidak` 或 `noadjust`。只接受既未加权也未聚类的 `regress`/`areg` 拟合，其余情形 `szroeter.ado` 同样拒绝。请用 `result.estat_szroeter(rhs=True)` 或 `westata.postestimation.szroeter.estat_szroeter(result, rhs=True)`；它没有被重新导出到 `ws`。

**签名**

```python
ws.estat_szroeter(result: 'Any', variables: 'Sequence[str] | None' = None, *, rhs: 'bool' = False, mtest: 'str | None' = None) -> 'SzroeterResults | SzroeterTable'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().estat_szroeter(rhs=True)
```

**输出**

```text

Szroeter's test for homoskedasticity
H0: Variance constant
Ha: Variance monotonic in variables

  Variable             chi2    df         p
  -----------------------------------------
  x1                 0.3760     1    0.5397
  x2                 0.1033     1    0.7479
  -----------------------------------------
```

**注意:** Stata 总是做多重检验但默认不做校正，因此单变量时丢弃校正后的 p 值并报告 `r(chi2)`/`r(df)`/`r(p)`，多变量时则把它放在 `r(mtest)` 矩阵里。此处单个变量返回单个结果，多个变量返回一张表；该表的 `to_dict()` 把 p 值列压平为 `{'p_<变量>': ...}`，`to_frame()` 则保留 chi2、df 与两个 p 值。

### `estat_weakrobust`

**Stata 指令:** `estat weakrobust`

对弱工具变量稳健的推断（Stata `estat weakrobust`）：报告 Anderson-Rubin 检验，其分布不依赖工具变量的强度。这是 Stata 在恰好识别模型下的默认；对过度识别模型，Stata 的默认是 Moreira 的条件似然比检验，而 CLR 需要模拟条件分布、本包未实现，因此过度识别拟合必须传入 `ar=True`，否则以该理由抛出 `NotImplementedError`。`betanull` 设定内生系数上的原假设：可用映射、按位置对应的序列，或 `None` 表示全为零。请用 `result.estat_weak_instrument_robust()` 或 `westata.postestimation.weakrobust.estat_weakrobust(result, ar=True)`；它没有被重新导出到 `ws`。

**签名**

```python
ws.estat_weakrobust(result: 'Any', *, ar: 'bool | None' = None, clr: 'bool | None' = None, betanull: 'Any' = None, ci: 'bool' = False, level: 'float' = 0.95) -> 'WeakRobustResults'
```

**示例**

```python
ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3]', base).fit().estat_weakrobust()
```

**输出**

```text

Weak-instrument-robust inference
Anderson-Rubin chi2(1) =    1.7805
               F(1,197) =    1.7538   Prob > F = 0.1869
```

**注意:** `betanull` 传序列时按**位置**对应，即 Stata 的 `copy` 子选项；长度不符会直接拒绝，而不是补齐或截断，因为两者都会检验与调用方书写不同的原假设。

### `linktest`

**Stata 指令:** `linktest`

Pregibon 的连接检验，用于发现设定错误（Stata `linktest`）。模型被**重新拟合**，用 `_hat`（拟合的线性指数）与 `_hatsq` 取代原有的回归元，报告的 t 为 `b[_hatsq]/se[_hatsq]`，自由度取**重估后**模型的残差自由度（`linktest.ado:131-132`）。由于该重估始终只有三个参数——`_hat`、`_hatsq` 与常数项——无论原模型如何，自由度都是 n-3，因此它并不等于原拟合的 `df_r`。平方项显著说明线性指数设定有误：函数形式不对，而不只是拟合不好。`xt*`、`iv*`、`sureg`、`mvreg`、`eivreg`、`zip` 与 `zinb` 会被拒绝，因为它们的线性指数不是单一的 `xb`。可通过 `result.linktest()` 调用。

**签名**

```python
ws.linktest(result: 'Any') -> 'LinkTestResults'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().linktest()
```

**输出**

```text

Pregibon's link test
H0: the link is specified correctly

  _hat        =  1.092729
  _hatsq      = -0.041148
  t           =   -0.7700
  P>|t|       =    0.4422   (df = 197)
```

**注意:** 独立函数为 `westata.postestimation.linktest.linktest(result)`——不是 `ws.linktest`；它需要估计样本数据与响应变量名，而这些只在公式接口下才会被保留。

### `suest`

**Stata 指令:** `suest model1 model2`

把多个拟合堆叠成一个参数向量与一个同时的夹心协方差（Stata `suest`）。跨模型分块**不为零**：每个观测的堆叠得分把两个模型的贡献放在一起，这正是模型共享观测时协方差仍然有效的原因。`cluster=` 先按簇把每个观测的堆叠得分求和，再做外积。各模型样本量必须相同；无法给出得分的模型——得分不是残差的非线性估计量，或没有设计矩阵——会抛出 `NotImplementedError`。可调用为 `result.suest(其他, ...)`——注意 `suest` 在这里是**方法**，不是顶层的 `ws.suest`；模块函数为 `westata.postestimation.suest.suest((模型1, 模型2), cluster=...)`，它把各拟合作为一个序列传入。

**签名**

```python
ws.suest(models: 'Sequence[Any]', *, names: 'Sequence[str] | None' = None, cluster: 'Any' = None, level: 'float' = 0.95, eform: 'bool' = False) -> 'SuestResults'
```

**示例**

```python
a = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
a.suest(ws.Regress.from_formula('y1 ~ x1 + x2', base).fit())
```

**输出**

```text

Simultaneous results for model1, model2                   Number of obs = 200

------------------------------------------------------------------------------
             |              Robust
             | Coefficient   std. err.      z   P>|z| [95% conf. interval]
-------------+----------------------------------------------------------------
model1_mean  |
    Intercept|   1.0050025   0.0742467  13.54   0.000   0.8594817   1.1505233
           x1|   0.8406445   0.0708411  11.87   0.000   0.7017986   0.9794905
           x2|  -0.5120870   0.0712620  -7.19   0.000  -0.6517580  -0.3724160
-------------+----------------------------------------------------------------
model2_mean  |
    Intercept|   0.9144680   0.0720331  12.70   0.000   0.7732857   1.0556503
           x1|   0.6070447   0.0688984   8.81   0.000   0.4720063   0.7420831
           x2|  -0.0243666   0.0761297  -0.32   0.749  -0.1735780   0.1248448
-------------+----------------------------------------------------------------
```

**注意:** 按 `suest.sthlp` 的建议，各分量应在**不带** `vce(robust)`/`vce(cluster)` 的情况下估计：`suest` 自身就给出稳健协方差，带稳健分量的结果会被重复校正。

### `newey_west`

**Stata 指令:** `newey y x1 x2, lag(2)`

Newey-West 回归，`newey 被解释变量 解释变量, lag(#)`（Stata `newey_west`）。它是一个**函数**而非类：传入公式与数据框，得到 NeweyWestResult。`lag` 必填且不得为负；`time=` 扮演 `tsset` 的角色并启用 `Checkt` 间隔校验，`force=True` 允许时间取值不等间隔；只接受 `aweight`。`e()` 集合被改写为 `newey_west` 自己的清单，因此 `regress` 会存而 `newey_west` 不存的键（`r2`、`rss`、`mss`、`rmse`、`sigma`、`ll` 等）会被**删除**，而不是留在里面。

**签名**

```python
ws.newey_west(formula: 'str', data: 'pd.DataFrame', *, lag: 'int', time: 'Any' = None, force: 'bool' = False, noconstant: 'bool' = False, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'NeweyWestResults'
```

**示例**

```python
ws.Newey.from_formula('y ~ x1 + x2', base, lag=2, time=np.arange(1.0, 201.0)).fit().summary(style='stata')
```

**输出**

```text

Regression with Newey–West standard errors      Number of obs     =        200
Maximum lag = 2                                 F(  2,       197) =     107.69
                                                Prob > F          =     0.0000

------------------------------------------------------------------------------
             |             Newey–West
           y | Coefficient  std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8406445   .0662943    12.68   0.000     .7099069    .9713822
          x2 |   -.512087   .0707643    -7.24   0.000    -.6516398   -.3725342
       _cons |   1.005003   .0768392    13.08   0.000     .8534696    1.156535
```

**注意:** 这里的 `time=` 数组扮演 `tsset` 的角色。`base` 自带的 `year` 列在各实体间重复 1..5，对整体样本并不等间隔，`newey_west` 会拒绝，除非给出 `force=True`；真正的时间序列两者都不需要。

### `unitroot`

**Stata 指令:** `dfuller y, lags(2)`

单位根检验，由 `test` 选择：`'adf'` 对应 Stata 的 `dfuller`，`'pp'` 对应 `pperron`，`'kpss'` 对应 `kpss`。`regression` 选择确定性项（`'c'`、`'n'`、`'ct'`、`'ctt'`），`autolag` 按 statsmodels 的方式选择滞后阶数，取 `None` 时则照用 `maxlag`，与 Stata 的 `lags(#)` 一致。对 ADF 而言，统计量与 MacKinnon p 值就是 Stata 跑的同一个检验，但**打印的临界值**不是 MacKinnon 响应面值：`dfuller.ado` 对一张六点表按 N 线性插值，本函数返回的正是该表的值，因此打印出的临界带与 Stata 相同。返回 UnitRootResult。

**签名**

```python
ws.unitroot(endog: 'Any', *, test: 'str' = 'adf', regression: 'str' = 'c', maxlag: 'int | None' = None, autolag: 'str | None' = None) -> 'UnitRootResults'
```

**示例**

```python
ws.unitroot(base['y'], test='adf', regression='c', maxlag=2)
```

**输出**

```text

Augmented Dickey–Fuller test for unit root
Variable: y                               Number of obs  = 197
                                          Number of lags =   2

H0: Random walk without drift, d = 0

                                       Dickey–Fuller
                   Test      -------- critical value ---------
              statistic           1%           5%          10%
--------------------------------------------------------------
 Z(t)            -6.706       -3.478       -2.884       -2.574
--------------------------------------------------------------
MacKinnon approximate p-value for Z(t) = 0.0000.
```

**注意:** p 值不受临界值约定的影响，仍是 MacKinnon 值；只有打印出的临界带来自 Stata 的那张表。

### `levin_lin_chu`

**Stata 指令:** `xtunitroot llc ypanel`

Levin-Lin-Chu 面板单位根检验（Stata `xtunitroot llc`）。数据框必须是长格式，面板列与时间列需显式命名。`constant` 与 `trend` 按 Stata 的 `noconstant` 与 `trend` 选择确定性设定：都不给为模型 1，只给常数为模型 2（默认），两者都给为模型 3。返回 LlcResult，打印内容为未调整 t、调整后的 t* 及其 p 值，以及面板规模。

**签名**

```python
ws.levin_lin_chu(data: 'pd.DataFrame', *, variable: 'str', entity: 'str', time: 'str', trend: 'bool' = False, constant: 'bool' = True, demean: 'bool' = False, lags: 'int | None' = None, hac_lags: 'int | None' = None) -> 'LlcResults'
```

**示例**

```python
ws.levin_lin_chu(base, variable='ypanel', entity='firm', time='year')
```

**输出**

```text
Levin-Lin-Chu unit-root test
  Unadjusted t   -15.8380
  Adjusted t*    -17.2339   p = 0.0000
  40 panels x 5 periods
```

**注意:** `lags=None` 时 LLC 采用 Stata 的**一个**滞后差分，而不是零——`_xturllc.ado` 设 `adf_lags = 1`，这与 IPS 检验不同，后者默认为零。弄反会让每个面板的样本错开一个观测。`hac_lags` 设定 Bartlett 核带宽，默认 `int(3.21 * T^(1/3))`。

### `im_pesaran_shin`

**Stata 指令:** `xtunitroot ips ypanel`

Im-Pesaran-Shin 面板单位根检验（Stata `xtunitroot ips`）。`trend=True` 在每个面板的 ADF 回归中加入线性趋势；`demean=True` 先剔除截面均值再跑各面板回归（即剔除截面均值的 IPS 检验）；`lags` 设定滞后差分阶数，取 `None` 即 Stata 默认为零。返回 IpsResult，打印 t-bar、t-tilde-bar、标准化后的 Z 及其 p 值。

**签名**

```python
ws.im_pesaran_shin(data: 'pd.DataFrame', *, variable: 'str', entity: 'str', time: 'str', trend: 'bool' = False, demean: 'bool' = False, lags: 'int | None' = None, level: 'float' = 0.05) -> 'IpsResults'
```

**示例**

```python
ws.im_pesaran_shin(base, variable='ypanel', entity='firm', time='year')
```

**输出**

```text
Im-Pesaran-Shin unit-root test
  t-bar     -2.4438
  t-tilde-bar -1.3463
  Z-t-tilde-bar -1.9852  p = 0.0236
  N = 40 panels x 5 periods
```

### `check_time_spacing`

**Stata 指令:** `(no Stata equivalent -- this is the Checkt routine inside newey.ado)`

判定时间变量的间隔：即 `newey.ado` 中的 `Checkt` 例程，之所以单独暴露，既因为 `newey_west` 需要它，也因为它是本包中唯一把 Stata 的 tsset 间隔规则写清楚的地方。返回 `(tflag, delta)`：`tflag` 为 0 表示间隔为 1 的等间隔，为 1 表示不等间隔，为 2 表示等间隔但间隔大于 1；等间隔时 `delta` 为公共间隔，否则为 `None`。差分按数组的**行顺序**计算，对应 Stata 的 `sort touse tvar`，所有比较都以浮点数进行。

**签名**

```python
ws.check_time_spacing(time_values: 'Any') -> 'tuple[int, float | None]'
```

**示例**

```python
ws.check_time_spacing(np.arange(1.0, 21.0))
```

**输出**

```text
(0, 1.0)
```

**注意:** 请传入整数（或浮点）时间序号，不要传日期：数组会被转成浮点数，因此 `datetime64` 列会变成**纳秒**，一天间隔的序列会被判为 `tflag=2`、`delta` 约 8.6e13，而不是间隔 1。

### `parse_exp_list`

**Stata 指令:** `(no single command -- implements the `exp_list` statistics syntax of [U] exp_list)`

按 `[U] exp_list` 的语法解析 `exp_list`，即 `table`、`estat` 与 `collect` 使用的统计表达式语言。既接受完全加括号的形式 `(mean=r(mean))`，也接受 Stata 允许的顶层裸形式（`or=(exp(_b[mpg]))`、`_b[x1]`）；结果是若干组构成的 `ParsedExpressionList`，每组包含具名的 `Statistic`，其表达式已被切分为 lookup/call/stat 节点。文本有误时抛出 `ExpListError`，而不是返回一个残缺的解析结果。

**签名**

```python
ws.parse_exp_list(text: 'str') -> 'ParsedExpressionList'
```

**示例**

```python
ws.parse_exp_list('(mean=r(mean)) (sd=r(sd))')
```

**输出**

```text
ParsedExpressionList(groups=(StatisticGroup(label=None, statistics=(Statistic(name='mean', expression=('stat', 'r', 'mean')),)), StatisticGroup(label=None, statistics=(Statistic(name='sd', expression=('stat', 'r', 'sd')),))))
```

### `normalize_weights`

**Stata 指令:** `[fw=], [aw=], [pw=], [iw=] -- the weight normalization rules of [U] 20.24`

按 Stata 对给定类型的规则归一化权重数组，返回 `WeightSpec`。四种类型的差异会改变数值：`fweight` 与 `iweight` 不做归一化，并以 `sum(w)` 作为有效样本量贡献；`aweight` 与 `pweight` 被重新缩放至和等于行数，并以 `N` 贡献；`pweight` 还会置 `implies_robust`，这是它与 `aweight` 唯一的区别。校验会拒绝未知类型、负/缺失/非有限权重，以及和为零的情况。

**签名**

```python
ws.normalize_weights(weights: 'Any', weight_type: 'str') -> 'WeightSpec'
```

**示例**

```python
s = ws.normalize_weights(np.array([1.0, 2.0, 3.0, 4.0]), 'fweight')
(s.effective_n, s.implies_robust, s.n_obs)
```

**输出**

```text
(10.0, False, 4)
```

**注意:** `effective_n` 才是自由度所用的量：这个四行 `fweight` 例子里为 10，因为每行按其权重计数。这正是频数权重下 `nobs` 与 `e(N)` 会分岔的原因。

### `ereturn_list`

**Stata 指令:** `ereturn list`

单个估计结果对应的 Stata `ereturn list` 四个区块：标量写作 `e(name) = value`，宏写作 `e(name) : "text"`，矩阵写作 `e(name) : r x c`，函数只列名字。某命令公布哪些标量由它自己决定，而 Stata 的选择比完整 `e()` 字典更窄，因此打印的是忠实子集而非全量转储。整段以空行开头，与 Stata 一致。

**签名**

```python
ws.ereturn_list(self) -> 'str'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.ereturn_list()
```

**输出**

```text

scalars:
                  e(N) =  200
              e(sum_w) =  200
               e(df_m) =  2
               e(df_r) =  197
                  e(F) =  90.99954130641439
                 e(r2) =  .4802098236178376
               e(rmse) =  1.048768791147598
                e(mss) =  200.1836988170982
                e(rss) =  216.6834475251831
               e(r2_a) =  .4749327659895922
                 e(ll) =  -291.7997221200006
               e(ll_0) =  -357.2327276994888
               e(rank) =  3

macros:
              e(title) : "Linear regression"
          e(marginsok) : "XB default"
                e(vce) : "ols"
             e(depvar) : "y"
                e(cmd) : "regress"
         e(properties) : "b V"
            e(predict) : "regres_p"
              e(model) : "ols"
          e(estat_cmd) : "regress_estat"

matrices:
                  e(b) :  1 x 3
                  e(V) :  3 x 3
               e(beta) :  1 x 2

functions:
             e(sample)
```

### `estat_bgodfrey`

**Stata 指令:** `estat bgodfrey, lags(#)`

Breusch-Godfrey 的 `lags` 阶序列相关 LM 检验。该检验把残差对**原始回归元加上滞后残差**回归；包含原始回归元才能保证有效性，省掉它们就变成了另一个（无效的）检验。滞后取自**时间轴**而非行轴：传 `time=`（估计样本的列名，或期数值数组）即可复现 `tsset` 语义——某个期在样本里缺失时该行的滞后是缺失值，而不是把缺口两侧的行接起来。实测 `icecream.dta` 删去 `time == 5` 后，Stata 为 4.220，按行序则为 3.286。缺失的滞后默认补 0，`nomiss0` 则保持缺失。稳健或聚类 VCE 之后、跨多个单位的面板数据上、以及非 `regress` 拟合上都会拒绝，与 Stata 的 r(198)/r(459)/r(321) 一致。

**签名**

```python
ws.estat_bgodfrey(result: 'Any', *, lags: 'int | Sequence[int]' = 1, nomiss0: 'bool' = False, time: 'str | Sequence[Any] | None' = None, delta: 'float' = 1.0, small: 'bool' = False) -> 'BgTestResults'
```

**示例**

```python
print(ws.estat_bgodfrey(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), lags=2))
```

**输出**

```text
None
```

### `estat_corrgram`

**Stata 指令:** `estat corrgram`

相关图：各滞后阶的自相关、偏自相关、Ljung-Box Q 统计量及其 p 值。默认阶数是 `max(1, min(int(n/2) - 2, 40))`（`corrgram.ado:18`）。偏自相关是残差对其前 k 阶滞后**带常数项**回归中第 k 阶的系数（`pac.ado:128-156`），不是 Yule-Walker 递推。`time=` 提供 `tsset` 时间轴，缺口处滞后即为缺失；Stata 此时打印 `(note: time series has 1 gap)`，本包一致。无法估计的偏自相关打印 `.` 且不画条形。

**签名**

```python
ws.estat_corrgram(result: 'Any', *, lags: 'int | None' = None, time: 'str | Any | None' = None, delta: 'float' = 1.0, noplot: 'bool' = False, yw: 'bool' = False) -> 'Correlogram'
```

**示例**

```python
print(ws.estat_correlogram(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), lags=4))
```

**输出**

```text
None
```

### `estat_dwatson`

**Stata 指令:** `estat dwatson`

残差一阶自相关的 Durbin-Watson d 统计量。Stata 把它打在一行里，形如 `Durbin–Watson d-statistic(  k,    N) = value`，标签里是 **en-dash（–）**，两个计数带填充；只给出数值不足以与打印输出比对。`time=` 即 `tsset` 的替代：跨缺口的那一对观测被跳过而不是相减，并先打印一行 `Number of gaps in sample = N`。实测 `icecream.dta` 删去 `time == 5` 后：`time=` 下为 .8930395，按行序为 1.0868969。

**签名**

```python
ws.estat_dwatson(result: 'Any', *, time: 'str | Any | None' = None, delta: 'float' = 1.0) -> 'DurbinWatsonResults'
```

**示例**

```python
print(ws.estat_dwatson(ws.Regress.from_formula('y ~ x1 + x2', base).fit()))
```

**输出**

```text
None
```

### `f_test`

**Stata 指令:** `test x1 = 0, x2 = 0 (joint F)`

已拟合结果上的 statsmodels 风格联合 F 检验。`r_matrix` 接受一个或多个以逗号分隔的约束字符串（或一个序列），按与 `test` 相同的 Stata 约束语法解析后，以 F 统计量联合报告。返回 `ContrastResults`，含 `statistic`、`pvalue`、`df_num`/`df_denom` 以及 `fvalue`/`tvalue` 别名。这是面向 statsmodels 生态的接口，并非 Stata 自身的 `test` 方法。

**签名**

```python
ws.f_test(self, r_matrix: 'Any', cov_p: 'Any' = None, invcov: 'Any' = None) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.f_test('x1 = 0, x2 = 0')
```

**输出**

```text
<F contrast: statistic=90.9995, pvalue=1.02109e-28, df_denom=197>
```

### `first_stage`

**Stata 指令:** `ivregress 2sls ..., first`

IV 拟合的第一阶段回归表（Stata `ivregress ..., first`）。每个内生回归元一段，以「First-stage regressions」开头，给出该方程的 F、R 方、调整 R 方与 Root MSE，随后是含外生变量与排除工具的系数表。这与 `estat_first_stage` 的输出不同——后者打印同一批方程的**诊断量**；Stata 两者都提供且互不替代，因此这里也都保留。

**签名**

```python
ws.first_stage(self) -> 'str'
```

**示例**

```python
r = ws.IV2SLS.from_formula('ytreat ~ x1 + [treat ~ x3]', base).fit()
r.first_stage()
```

**输出**

```text
First-stage regressions
-----------------------

                                                        Number of obs =    200
                                                        F(2, 197)     =  36.02
                                                        Prob > F      = 0.0000
                                                        R-squared     = 0.2678
                                                        Adj R-squared = 0.2603
                                                        Root MSE      = 0.4139

------------------------------------------------------------------------------
       treat | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .0022204   .0291298     0.08   0.939    -.0552258    .0596667
          x3 |   .2398927   .0287406     8.35   0.000     .1832141    .2965714
       _cons |   .6613358   .0293962    22.50   0.000     .6033641    .7193075
------------------------------------------------------------------------------
```

### `get_influence`

**Stata 指令:** `(no Stata equivalent -- statsmodels OLSInfluence names)`

已拟合结果的影响度量，命名沿用 statsmodels 的 `OLSInfluence`。返回字典，含 `hat_matrix_diag`（杠杆）、`resid`、`resid_studentized_internal`、`resid_studentized`、`standardized_resid`、`cooks_distance`（数组加观测索引）与 `nobs`。只提供基于杠杆的度量：删除诊断需要逐观测重新拟合，返回「看起来合理但错误」的数组被认为比不提供该键更糟。

**签名**

```python
ws.get_influence(self) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.get_influence()['hat_matrix_diag'][:5]
```

**输出**

```text
[0.024179 0.010089 0.005392 0.011287 0.005195]
```

### `t_test`

**Stata 指令:** `test x1 = 0 (single restriction, t form)`

单个线性约束的 statsmodels 风格 t 检验。`r_matrix` 是一个约束字符串（或单元素序列）；`use_t` 强制采用 t 形式，其统计量为相应 F 的平方根。返回 `ContrastResults`，含 `statistic`、`pvalue`、单约束可用的 `conf_int()` 以及 `fvalue`/`tvalue` 别名。若要检验多个联合约束，请改用 `f_test`。

**签名**

```python
ws.t_test(self, r_matrix: 'Any', cov_p: 'Any' = None, use_t: 'bool | None' = None) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.t_test('x1 = 0')
```

**输出**

```text
<t contrast: statistic=11.5997, pvalue=4.75584e-24, df_denom=197>
```

### `wntestq`

**Stata 指令:** `wntestq varname, lags(#)`

白噪声的混成（Ljung-Box）检验：序列到 `lags` 阶的自相关是否联合为零。与 `estat bgodfrey` 不同，它检验的是**序列**而非回归残差，因此传入数值序列，或一个你要取其残差的结果对象。默认阶数是 `max(1, min(int(n/2) - 2, 40))`（`ac.ado:71`），与上一次回归估了几个参数无关，且有 **40 的上限**——n = 758 时 Stata 报 chi2(40)，而不是 377。`time=` 给它 `tsset` 的时间轴；有缺口时那些配对从自协方差和中剔除，并多打一行 `(note: time series has N gaps)`。

**签名**

```python
ws.wntestq(result: 'Any', *, lags: 'int | None' = None, time: 'str | Any | None' = None, delta: 'float' = 1.0) -> 'PortmanteauResults'
```

**示例**

```python
print(ws.wntestq(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), lags=2))
```

**输出**

```text
None
```


## 已拟合结果对象

### `StataResults`

**Stata 指令:** `(the object every estimation command returns, analogous to Stata's e() results)`

每个 `fit()` 返回的对象。它带有 statsmodels 兼容接口（`params`、`bse`、`pvalues`、`conf_int`、`cov_params`）、以字典形式提供的 Stata `e()` 宏，以及作为方法提供的后估计命令——`test`、`lincom`、`margins`、`predict` 和二十个 `estat_*` 转发器。拟合之后的日常工作大多在这里完成。

**签名**

```python
ws.StataResults(*, params: 'np.ndarray', param_names: 'list[str]', cov: 'np.ndarray', resid: 'np.ndarray', fittedvalues: 'np.ndarray', nobs: 'int', df_resid: 'float', df_model: 'float', dist: 'str' = 't', model_name: 'str' = '', cov_type: 'str' = 'nonrobust', e: 'Mapping[str, Any] | None' = None, design_matrix: 'tuple[np.ndarray, list[str]] | None' = None, model_data: 'pd.DataFrame | None' = None, level: 'float | None' = None) -> 'None'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.e['r2']
```

**输出**

```text
0.4802098236178376
```

**注意:** `e()` 的键集逐命令不同，并不统一；假定它统一正是凭空添加键的来源。`e(ic)`、`e(aic)`、`e(title)` 都是某些命令有、某些命令没有。

### `params`

**Stata 指令:** `regress -- the `Coef.` column, i.e. `e(b)``

点估计值，以 `param_names` 为索引的 `pandas.Series`，顺序与构建设计矩阵时的列序一致。该顺序是 patsy 的顺序，常数项排在最前（`Intercept`），而 Stata 的 `e(b)` 把 `_cons` 排在最后；两个向量数值相同但顺序不同。要与 Stata 的 `e(b)` 对比时请用 `stata_params`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.params
```

**输出**

```text
Intercept    1.005003
x1           0.840645
x2          -0.512087
Name: params, dtype: float64
```

### `bse`

**Stata 指令:** `regress -- the `Std. err.` column`

标准误，即 `cov_type` 所选协方差矩阵对角线的平方根。它在构造时由 `cov` 一次算出，因此之后改动协方差不会改变 `bse`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.bse
```

**输出**

```text
Intercept    0.074428
x1           0.072471
x2           0.074822
Name: bse, dtype: float64
```

### `pvalues`

**Stata 指令:** `regress -- the `P>|t|` column; logit -- the `P>|z|` column`

各系数为零这一原假设的双侧 p 值。参照分布由 `dist` 决定：`dist` 为 `"t"` 时用自由度为 `df_resid` 的 Student t 分布，为 `"z"` 时用标准正态分布。因此聚类 VCE 下 `df_resid` 为 `G - 1` 的模型用的是该计数，而不是 `nobs - k`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.pvalues
```

**输出**

```text
Intercept    7.633899e-30
x1           4.755835e-24
x2           9.518706e-11
Name: pvalues, dtype: float64
```

### `tvalues`

**Stata 指令:** `regress -- the `t` column`

系数除以其标准误，即便对基于 z 的模型也始终命名为 `tvalues`。它是检验统计量，而非严格意义上的 t 统计量：对 logit 拟合，这些数字就是 Stata 打印的 z 值。`zvalues` 是同一对象，只是用了分布所对应的名字。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.tvalues
```

**输出**

```text
Intercept    13.502927
x1           11.599724
x2           -6.844043
Name: tvalues, dtype: float64
```

### `zvalues`

**Stata 指令:** `logit, probit, poisson -- the `z` column`

系数为零这一原假设的正态统计量。它与 `tvalues` 在数值上完全相同（两者都是 `params / bse`），之所以以这个名字暴露，是为了让下游代码能按推断分布分支而无需重算。它是别名而非独立计算，因此返回的 Series 仍带有 `tvalues` 这个名字。

**示例**

```python
r = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
r.zvalues
```

**输出**

```text
Intercept    1.032644
x1           3.466025
x2          -0.888860
Name: tvalues, dtype: float64
```

### `fvalue`

**Stata 指令:** `regress -- the `F(k, n-k)` model test`

模型的联合 F 统计量，取自 `e(F)`；命令不存该宏时为 NaN。基于似然的命令改报卡方模型检验，存为 `e(chi2)`，因此 logit 或 Poisson 拟合后 `fvalue` 是 NaN——这是正确的“不存在”，而非漏算。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.fvalue
```

**输出**

```text
90.99954130641439
```

### `llf`

**Stata 指令:** `e(ll) -- the log-likelihood`

最大化对数似然，取自 `e(ll)`；命令不记录该宏时为 NaN。`estat ic` 与 `lrtest` 的统计量都由这个数构成，因此此处报 NaN 的拟合无法支撑这两者。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.llf
```

**输出**

```text
-291.7997221200006
```

### `aic`

**Stata 指令:** `e(aic) -- note that `estat ic` is the surface that matches Stata's printed table`

取自 `e(aic)` 的 AIC；命令不记录该宏时为 NaN。对 `regress` 而言这不是 `estat ic` 打印的那个数：`regress` 根本不存 AIC，此处暴露的值在正态偏差尺度上，即 `N log(rss/N) + 2k`，与似然尺度的 `-2 logL + 2k` 是不同的量。对确实存 `e(aic)` 的命令，两者一致。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
(r.aic, ws.estat_ic(r).aic)
```

**输出**

```text
(589.5994442400012, 589.5994442400012)
```

**注意:** 不要把 `result.aic` 与 `regress` 拟合的 `estat ic` 输出相比；两者尺度不同。`e(_aic_is_stata)` 记录适用的是哪一种含义，摘要表仅在该标志表明该值即 Stata 的值时才打印 AIC。

### `bic`

**Stata 指令:** `e(bic) -- with the same caveat as `aic``

取自 `e(bic)` 的 BIC；命令不记录该宏时为 NaN。`aic` 的尺度注意事项同样适用：`regress` 之后存的值是正态偏差形式 `N log(rss/N) + k log(N)`，而非 `estat ic` 打印的似然尺度准则。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
(r.bic, ws.estat_ic(r).bic)
```

**输出**

```text
(599.4943963396453, 599.4943963396453)
```

### `nobs`

**Stata 指令:** `e(N) / the `Number of obs` line`

估计样本的行数，为整数。在频数权重下它刻意不等于 `e(N)`：使用 `fweight` 时行是重复计数，因此 `e(N)` 变为 `sum(w)`，而 `nobs` 仍是行数。有效样本量请用 `result.e['N']`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
(r.nobs, r.e['N'])
```

**输出**

```text
(200, 200.0)
```

### `df_model`

**Stata 指令:** `e(df_m) -- model degrees of freedom`

模型自由度，即模型检验施加的约束个数：不含常数项的回归元个数。它取自 `e(df_m)`，因此单回归元模型的值为 1 而非 2，尽管系数向量有两个元素。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.df_model
```

**输出**

```text
2.0
```

### `df_resid`

**Stata 指令:** `e(df_r) -- residual degrees of freedom`

参照分布使用的分母自由度。它并不总是 `nobs - k`：聚类 VCE 下为 `G - 1`，即聚类数减一。本属性返回估计器在拟合时算出的值；`e(df_r)` 是另一回事，因为该宏只对非 z 模型存在（或由 `tobit`、`xtivreg` 等估计器显式提供），因此 logit 拟合在这里有 `df_resid`，却没有 `e(df_r)`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1', base).fit(cov_type='cluster', cov_kwds={'groups': base['firm']})
(r.df_resid, r.cov_type)
```

**输出**

```text
(39.0, 'CLUSTER')
```

### `dist`

**Stata 指令:** `(no Stata equivalent -- Stata picks t or z per command and stores it in e() indirectly)`

推断所使用的参照分布：`"t"` 表示 t 统计量与 t 置信区间，`"z"` 表示正态检验。它由估计器而非调用者决定，`pvalues` 与 `conf_int` 正是据此分支。线性拟合报 `t`；logit、probit 与计数模型报 `z`。

**示例**

```python
r = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
r.dist
```

**输出**

```text
z
```

### `model_name`

**Stata 指令:** `e(cmd) -- the command name, e.g. `regress``

产生该结果的估计器对应的 Stata 命令名——`regress`、`logit`、`reghdfe` 等——它同时也是摘要打印的标签。估计器未记录 `e(cmd)` 时，用该值合成，因此 `result.e['cmd']` 总是可用，尽管 Stata 本身总是会存它。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.model_name
```

**输出**

```text
regress
```

### `cov_type`

**Stata 指令:** `e(vce) / e(vcetype) -- the `Covariance Type` line of the summary`

所用协方差估计器的标签，用于展示与审计：默认 `nonrobust`，异方差稳健为 `HC1`，聚类为 `cluster`。它是记录下来的标签而非开关，事后修改不会改变任何东西，因为矩阵本身在拟合时已构建完成。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit(cov_type='HC1')
r.cov_type
```

**输出**

```text
HC1
```

### `cov`

**Stata 指令:** `e(V) -- the coefficient covariance matrix`

系数协方差矩阵，为 `k x k` 的 numpy 数组，已包含所请求的全部小样本修正。它与 `cov_params()` 返回的是同一对象；`cov_params()` 的存在只是为了满足按方法调用的 statsmodels 兼容代码。顺序遵循 `param_names`，即 patsy 顺序，而非 Stata 的 `e(V)` 顺序。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
np.round(r.cov, 4)
```

**输出**

```text
[[ 0.0055 -0.0003 -0.0004]
 [-0.0003  0.0053  0.    ]
 [-0.0004  0.      0.0056]]
```

### `e`

**Stata 指令:** `e() -- the stored estimation results`

以字典式对象提供的 Stata `e()` 宏，同时支持下标与属性访问。下标访问保持普通映射语义，命令未存的宏会抛 `KeyError`；属性访问则刻意宽容，返回 `None`。键集逐命令不同——假定它统一，正是手册里凭空多出键的原因：`regress` 在 `estat ic` 尺度上不存 `aic`，`tobit` 则根本不存 `aic`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
sorted(r.e)
```

**输出**

```text
['F', 'N', 'aic', 'bic', 'cmd', 'depvar', 'df_m', 'df_r', 'estat_cmd', 'll', 'll_0', 'marginsok', 'model', 'mss', 'predict', 'properties', 'r2', 'r2_a', 'rank', 'rmse', 'rss', 'sum_w', 'title', 'vce', 'vcetype']
```

**注意:** 有两个宏是合成出来的，因为每条命令都记录它们：`e(depvar)` 取自响应变量名，`e(cmd)` 取自 `model_name`。`e(cmdline)` 刻意不合成——它记录的是用户键入的原样命令（含选项），本包没有该字符串，编造一个即为伪造值。

### `fittedvalues`

**Stata 指令:** `predict, xb -- the linear prediction`

估计样本上的拟合值，长度为 `nobs`、按行序排列的 numpy 数组。加权拟合时它们是加权最小二乘问题的预测值，而非加权后的拟合值。`predict(kind='xb')` 会从保留下来的设计矩阵重算同一个量，样本外数据应改用该入口。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.fittedvalues[:5]
```

**输出**

```text
[2.524914 0.144945 1.126616 2.107762 0.869349]
```

### `resid`

**Stata 指令:** `predict, residuals -- the residuals`

估计样本上的残差，即 `y - fittedvalues`，长度为 `nobs` 的 numpy 数组。它们是原始残差，而非标准化或学生化残差；加权拟合时它们是原始离差，而非加权残差。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.resid[:5]
```

**输出**

```text
[-0.245449 -0.01285  -1.598986  0.354059  0.682509]
```

### `rsquared`

**Stata 指令:** `e(r2)`

取自 `e(r2)` 的 R²；命令不记录该宏时为 NaN。它属于 OLS 一族；极大似然族改在 `e(r2_p)` 中存伪 R²，此处留作 NaN，因此这里的 NaN 表示“该模型没有 R²”，而非计算失败。logit、probit 与计数模型请读 `e['r2_p']`。

**示例**

```python
ols = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
lg = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
((ols.rsquared, lg.rsquared), lg.e['r2_p'])
```

**输出**

```text
((0.4802098236178376, nan), 0.05037590968400629)
```

### `rsquared_adj`

**Stata 指令:** `e(r2_a)`

取自 `e(r2_a)` 的调整 R²；命令不记录该宏时为 NaN。与 `rsquared` 一样它属于线性族，其自由度修正使用有效样本量，因此频数加权拟合按 `sum(w)` 而非行数修正。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.rsquared_adj
```

**输出**

```text
0.4749327659895922
```

### `model_data`

**Stata 指令:** `e(sample) / the estimation sample`

该拟合所用的估计样本数据框。Stata 通过 `e(sample)` 与保存的数据集提供同一信息；这里直接就是数据框，因此需要重读估计数据的后估计命令（如 `linktest`、`estat_mundlak`、需显式样本的 `predict`）可以直接从结果对象工作，无需调用者再次传入数据。

**示例**

```python
r = ws.Regress.from_formula("y ~ x1 + x2", base).fit()
list(r.model_data.columns)
```

**输出**

```text
['y', 'x1', 'x2', 'x3', 'yb', 'ycnt', 'ycens', 'lo', 'hi', 'y1', 'y2', 'firm', 'year', 'ypanel', 'treat', 'ytreat', 'sel', 'yselect']
```

**注意:** 只有保留了样本的估计器才带有它；假定它总是存在，会让后估计调用在深处失败而不是在调用处失败。

### `converged`

**Stata 指令:** `e(converged) -- 1 if the optimizer converged`

优化器是否报告收敛，取自 `e(converged)`。该宏缺失时报 `True` 而非 `False`：缺失意味着估计器根本不跑迭代优化，闭式解没有“收敛失败”可言。因此 `True` 在此有两种含义：对 ML 拟合是“已收敛”，对 OLS 是“不适用”。

**示例**

```python
r = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
(r.converged, r.iterations, r.grad_norm)
```

**输出**

```text
(True, 3.0, nan)
```

### `iterations`

**Stata 指令:** `e(ic) -- the number of iterations`

优化器迭代次数，取自 `e(ic)`；帮助文件将该宏说明为迭代次数。估计器非迭代或后端未报告计数时为 NaN。它是浮点数而非整数，因此非迭代拟合可以与“零次迭代即收敛”的拟合区分开。

**示例**

```python
r = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
r.iterations
```

**输出**

```text
3.0
```

### `grad_norm`

**Stata 指令:** `e(gradient_norm) -- the norm of the gradient at the reported estimate`

所报告估计值处的梯度范数，取自 `e(gradient_norm)`。数值很小是 `converged` 的数值对应物：优化器在它接近零时停止。后端未报告时它一律为 NaN，这是刻意的，因为 `0.0` 会被读作“精确收敛”，调用者将无法把它与“数据不可得”区分开。

**示例**

```python
r = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
r.grad_norm
```

**输出**

```text
nan
```

### `param_names`

**Stata 指令:** `row names of e(b) -- but in patsy spelling and order`

系数名，按系数顺序排列的字符串列表。拼写是 patsy 的：`Intercept` 在前，因子水平写作 `foreign[T.Foreign]`，交互项用 `:`。Stata 则把 `_cons` 排在最后、裸哑变量写作 `foreign`、交互项用 `#`；`stata_param_names` 负责该转换。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.param_names
```

**输出**

```text
['Intercept', 'x1', 'x2']
```

### `test`

**Stata 指令:** `test x1 = 0`

线性假设的 Wald 检验（Stata `test`）。裸系数列表（`'x1 x2'`）检验**每一个**都为零——这是联合检验，不是检验它们之和——`*` 按通配符展开；`'x1 = x2'` 以及链式写法 `'x1 = x2 = x3'` 检验相应的等式；多个约束可在同一个字符串里用逗号分隔，也可作为多个实参传入。`coef=True` 还会返回一个字典，包含 Stata 的受约束估计 `b_c = b - VR'(RVR')^-1(Rb - r)`、其协方差以及检验本身。统计量在模型报告 t 时为 F、报告 z 时为 chi2，分母自由度为 `df_resid`——聚类 VCE 下是 `G - 1`，不是 `nobs - k`。可通过 `result.test(...)` 调用。

**签名**

```python
ws.test(self, *specs: 'Any', coef: 'bool' = False, mtest: 'str | None' = None, df: 'int | None' = None) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.test('x1 = 0')
```

**输出**

```text

 ( 1)  x1 = 0

       F(  1,   197) =  134.55
            Prob > F =    0.0000
```

**注意:** 裸系数列表中出现常数是错误而非假设：Stata 对此返回 `r(111) '<n>' not found`，因此应把它放在 `=` 的右侧（`'x1 = 0'`），那里是允许的。

### `lincom`

**Stata 指令:** `lincom x1 - x2`

系数的一个线性组合（Stata `lincom`）：`L b`，标准误为 `sqrt(L V L')`，并沿用模型自身的参考分布。裸常数会被移到所打印约束的右端，且从不进入方差，因此 `lincom('2*x1 - x2 + 3')` 与 `lincom('2*x1 - x2')` 的标准误完全相同。`=` 号或逗号会被拒绝——Stata 的语法只有**一个**表达式，逗号分隔的是表达式与选项——多个组合应交给 `test`。`eform=True` 报告 `exp(Lb)` 并对区间取指数。返回 LincomResult，其 `to_dict()` 给出 Stata 的 `r()` 名称。

**签名**

```python
ws.lincom(self, expression: 'str', *, level: 'float' = 0.95, eform: 'bool' = False, or_: 'bool' = False, irr: 'bool' = False, rr: 'bool' = False, hr: 'bool' = False, shr: 'bool' = False) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.lincom('x1 - x2')
```

**输出**

```text

 ( 1)  x1 - x2 = 0

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         (1) |   1.352732   .1039679    13.01   0.000     1.147699    1.557764
------------------------------------------------------------------------------
```

**注意:** 对基于 z 的拟合，统计量存为 `r(z)`，而 `r(df)` 确实不存在——按另一个名字去取会一无所获，这与 Stata 一致，而不是强行造出一个值。

### `predict`

**Stata 指令:** `predict yhat, pr`

按类型预测（Stata `predict 新变量, <类型>`）。`kind` 选择类型，`exog` 默认取结果中保留的设计矩阵，因此常见的样本内调用无需参数。可用类型因估计量而异——`xb`、`stdp` 对每个模型都有；`pr` 用于 logit/probit/poisson/有序/tobit；`n`、`ir` 用于计数模型；`e`、`ystar` 用于 tobit/区间回归；`score` 用于 logit/probit/poisson；`hat`、`cooksd`、`dfbeta` 等用于 regress——权威清单是 `westata.postestimation.predict.supported_types(model_name)`。未保留设计矩阵的结果会抛出 `ConsistencyError`，并给出针对该估计量的具体解释，而不是笼统信息。

**签名**

```python
ws.predict(result: 'Any', exog: 'np.ndarray', kind: 'str | None' = None, *, lower: 'float | None' = None, upper: 'float | None' = None, outcome: 'int | None' = None, n: 'int | float | None' = None, nooffset: 'bool' = False) -> 'np.ndarray'
```

**示例**

```python
ws.Logit.from_formula('yb ~ x1 + x2', base).fit().predict(kind='pr')[:6]
```

**输出**

```text
[0.76494  0.407506 0.547025 0.670233 0.518222 0.633899]
```

**注意:** 在 `reghdfe` 之后不提供任何类型：被吸收的效应是否计入预测值是一个真实的选择，Stata 用不同选项表达它，而默默返回其中一种会是静默的错误。在 `xtreg` 之后各类型可用，`xb` 不含面板效应，这是 Stata 的默认（`xtreg_postestimation.sthlp:128`）；`xbu` 是把它加回来的变体。

### `summary`

**Stata 指令:** `(no Stata equivalent -- renders the estimation table Stata prints)`

渲染拟合的文本摘要。`style='stata'`（默认）打印同一命令在 Stata 中的版式——`regress` 为方差分析加拟合块与系数表，离散选择模型为 LR 卡方表头与 z 统计量；`style='statsmodels'` 则打印 statsmodels 风格的表。它**返回**字符串而不是直接打印，因此在 notebook 中可显示，也能原样写入文件。`theta=True` 是 Stata 的 `xtreg ..., re theta` 报告选项：在面板表头与系数表之间插入估计出的准去均值系数。平衡面板打印一行（`theta        = .81012778`）；不平衡面板则以带横线的方框打印 `e(thta_min)` … `e(thta_max)` 五个百分位，因为此时 theta 取决于各实体自身的组大小，没有单一数值可报。只有 `xtreg, re` 接受它——Stata 对 `xtreg ..., fe/be/mle theta` 报 `option theta not allowed`（r(198)）——因此在其他估计量和 `style='statsmodels'` 下该开关无效果。

**签名**

```python
ws.summary(self, style: 'str' = 'stata', *, odds_ratio: 'bool' = False, first: 'bool' = False, theta: 'bool' = False, coeflegend: 'bool' = False) -> 'str'
```

**示例**

```python
ws.PanelRegressRE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(theta=True)
```

**输出**

```text

Random-effects GLS regression                   Number of obs     =        200
Group variable: firm                            Number of groups  =         40

R-squared:                                      Obs per group:
     Within  = 0.3669                                         min =          5
     Between = 0.2363                                         avg =        5.0
     Overall = 0.2957                                         max =          5

                                                Wald chi2(2)      =     101.64
corr(u_i, X) = 0 (assumed)                      Prob > chi2       =     0.0000
theta        = .50990203

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7277599    .073114     9.95   0.000     .5844592    .8710606
          x2 |   -.119745   .0784768    -1.53   0.127    -.2735566    .0340667
       _cons |   .8440041   .1428722     5.91   0.000     .5639798    1.124028
-------------+----------------------------------------------------------------
     sigma_u |  .78751004
     sigma_e |  .99008668
         rho |  .38750008   (fraction of variance due to u_i)
------------------------------------------------------------------------------
```

### `wald_test`

**Stata 指令:** `(no Stata spelling -- Stata expresses the same restriction as 'test x1 = 0')`

与 statsmodels 兼容的联合 Wald 检验：`R b = q`，`R` 每行一个约束、**每列对应一个参数**，`q` 默认为零。`scalar=True` 返回 F 检验且 `df_denom = df_resid`，`scalar=False` 返回 chi2 检验，这正是 statsmodels 自身的行为；返回对象与 `test` 返回的是同一个 `WaldTest`，暴露 `statistic`、`df`（分子自由度）、`df_denom`、`pvalue` 与 `distribution`。需要 Stata 的约束语法时请用 `test`——这里是矩阵接口，形状不匹配会抛出 `ValueError`，而不是猜你想检验哪些参数。

**签名**

```python
ws.wald_test(self, R: 'Any', q: 'Any' = None, scalar: 'bool' = True) -> 'Any'
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.wald_test(np.array([[0.0, 1.0, 0.0]]), scalar=False)
```

**输出**

```text

 ( 1)  x1 = 0

       chi2(  1) =  134.55
            Prob > chi2 =    0.0000
```

### `cov_params`

**Stata 指令:** `matrix list e(V)`

系数协方差矩阵，以纯 numpy 数组返回，顺序为 `param_names` 的顺序。那是 patsy 的顺序，截距在前、因子水平按它自己的写法拼名，**不是** Stata `e(V)` 的顺序——Stata 把 `_cons` 放在最后，同一个约束的写法也不同。`stata_cov_params` 与 `stata_params` 给出置换并改名后的版本，`estat_vce` 则按 Stata 的样式打印。返回的是内部存储的数组本身，不是副本。

**签名**

```python
ws.cov_params(self) -> 'np.ndarray'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().cov_params()
```

**输出**

```text
[[ 0.00554  -0.000302 -0.000357]
 [-0.000302  0.005252  0.000021]
 [-0.000357  0.000021  0.005598]]
```

### `conf_int`

**Stata 指令:** `(no Stata command -- the confidence-interval columns Stata prints in the estimation table)`

系数的置信区间，返回带 `lower` 与 `upper` 两列、以参数名为索引的 DataFrame。默认 `alpha=0.05`；`dist='t'` 时临界值取自由度为 `df_resid` 的 t 分布，`dist='z'` 时取标准正态，与系数表的选择一致。`alpha` 超出 (0, 1) 会抛出 `ValueError`。索引按 `param_names` 顺序，因此与 `params`、`bse` 对齐，而不是与 Stata 的 `e(b)` 对齐。

**签名**

```python
ws.conf_int(self, alpha: 'float | None' = None) -> 'pd.DataFrame'
```

**示例**

```python
ws.Regress.from_formula('y ~ x1 + x2', base).fit().conf_int(alpha=0.10)
```

**输出**

```text
              lower     upper
Intercept  0.882000  1.128005
x1         0.720877  0.960412
x2        -0.635740 -0.388434
```

### `fitted_series`

**Stata 指令:** `predict yhat, xb -- with the estimation sample's index`

以 `pandas.Series` 给出的拟合值，带估计样本索引、名称为 `fittedvalues`。它是普通 `fittedvalues` ndarray 的带标签版本：若把后者直接换成 Series 会破坏按位置访问，因此另设此名。当拟合未保留观测标签时，索引退化为 `RangeIndex`——这是诚实的做法：数值仍在，标签只表示「第 i 行」。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.fitted_series.head()
```

**输出**

```text
0    2.524914
1    0.144945
2    1.126616
3    2.107762
4    0.869349
Name: fittedvalues, dtype: float64
```

### `level`

**Stata 指令:** `regress ..., level(90)`

`conf_int()` 与打印区间使用的置信水平，以**分数**表示（Stata 的 `level(90)` 对应 `0.90`），默认 `0.95`。用 `level=` 拟合的模型会记录它，因此以 90% 估计的结果默认打印90% 区间，除非调用者显式传入 `alpha`。Stata 的 `level(#)` 收的是**百分数**；各估计器两种写法都接受并归一化——因为把 `0.90` 当百分数解读会悄悄产生 0.9% 的区间，而症状只是「区间看起来太窄」。

**示例**

```python
ws.Regress.from_formula('y ~ x1', base).fit(level=90).conf_int()
```

**输出**

```text
              lower     upper
Intercept  0.836140  1.108573
x1         0.709618  0.975431
```

**注意:** 该属性返回分数；`conf_int()` 仍接受显式 `alpha`，那一次调用里它会覆盖已记录的水平。它只影响区间的报告，**不改变任何系数或标准误**。

### `model`

**Stata 指令:** `(no Stata equivalent -- a statsmodels interop shim)`

以 statsmodels 消费者期待的形式给出的已拟合模型。`statsmodels.stats.anova.anova_lm` 会读取 `res.model` 并由其重新拟合；缺少该属性时该调用会抛 AttributeError。返回的 `ResultModel` 只暴露 `endog`、`exog`、`exog_names` 以及返回本结果自身的 `fit()`——足以满足 `anova_lm` 的契约，而不冒充真正的 statsmodels 模型。过度模仿会诱使调用方依赖并不存在的行为。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.model
```

**输出**

```text
<ResultModel: 200 obs, 3 params>
```

### `odds_ratios`

**Stata 指令:** `logit ..., or  (column, not a separate function)`

这不是一个导出的函数。`logit ..., or` 通过 `result.summary(style="stata", odds_ratio=True)` 表达：对估计值、其标准误和两个区间端点取指数，并把列名改为 `Odds ratio`；z 与 P>|z| **不变**，因为它们由原始尺度计算。

**示例**

```python
print(ws.Logit.from_formula('yb ~ x1 + x2', base).fit().summary(style='stata', odds_ratio=True)[-400:])
```

**输出**

```text
None
```

### `resid_series`

**Stata 指令:** `predict e, residuals -- with the estimation sample's index`

以 `pandas.Series` 给出的残差，带估计样本索引、名称为 `resid`，是普通 `resid` ndarray 的带标签版本。它为兼容 statsmodels 而设，同时不改动 ndarray 的按位置访问行为；拟合未保留行标签时索引退化为 `RangeIndex`。对应的拟合值见 `fitted_series`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.resid_series.head()
```

**输出**

```text
0   -0.245449
1   -0.012850
2   -1.598986
3    0.354059
4    0.682509
Name: resid, dtype: float64
```

### `response_name`

**Stata 指令:** `e(depvar)`

被解释变量名，用于标题与列头。有的估计量把它设为实例属性，有的不设（ARIMA 与 GARCH 属于后者），因此该属性回退到 `e(depvar)`——每个拟合都会携带的宏——从而与基于公式的估计量给出相同答案。子类若赋值 `self.response_name` 仍然优先，因为先查实例字典。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.response_name
```

**输出**

```text
y
```

### `stata_cov_params`

**Stata 指令:** `e(V)`

按与 `stata_params` 相同的顺序重排后的协方差矩阵，为 numpy 数组。对含义不明确的因子项，它抛出与名称访问相同的拒绝，因此调用者不会拿到一个行序与 Stata 静默不一致的矩阵。比较对象是 Stata 的 `e(V)` 时请用它而非 `cov`。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
np.round(r.stata_cov_params, 4)
```

**输出**

```text
[[ 0.0053  0.     -0.0003]
 [ 0.      0.0056 -0.0004]
 [-0.0003 -0.0004  0.0055]]
```

### `stata_factor_terms`

**Stata 指令:** `i.<var> -- the explicit factor expansion in a varlist`

无法重建其 Stata `e(b)` 拼写的因子项，为排序后的列表；当每个系数都有明确的 Stata 拼写时为空。Stata 把显式 `i.foreign` 展开为每个水平一行再加一行显式零基准（`0b.foreign`），而本包只有一个水平列，故不存在一一映射。裸二元列不会出现在此，因为 Stata 用变量名为其单独一行命名。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + C(yb)', base).fit()
r.stata_factor_terms
```

**输出**

```text
['yb']
```

**注意:** 此处非空意味着该结果上的 `stata_param_names`、`stata_params` 与 `stata_cov_params` 都会抛 `NotImplementedError`；请改用 `params`/`bse` 对比，或把因子编码为哑变量后重新拟合。

### `stata_param_names`

**Stata 指令:** `the row names of e(b) as Stata spells and orders them`

按 Stata 的 `e(b)` 顺序与拼写给出的系数名：先是回归元，然后 `_cons` 在最后，最后是 `cut1` 或 `lnalpha` 等辅助参数。`Intercept` 变为 `_cons`，裸因子列取变量名而省略水平，`:` 变 `#`，前导 `/` 被去掉。对显式 `C(...)` 因子会抛 `NotImplementedError`，因为 Stata 为每个水平给一行再加一行零基准，不存在一一映射。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
(r.param_names, r.stata_param_names)
```

**输出**

```text
(['Intercept', 'x1', 'x2'], ['x1', 'x2', '_cons'])
```

### `stata_params`

**Stata 指令:** `e(b)`

重排为 Stata `e(b)` 顺序与拼写的系数向量：`_cons` 移到末尾而非开头，因子与交互项名称重写。它是属性而非方法——写 `r.stata_params`，不要写 `r.stata_params()`。数值与 `params` 完全相同，只是顺序与标签不同，与 Stata fixture 对比时应用此视图。

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.stata_params
```

**输出**

```text
x1       0.840645
x2      -0.512087
_cons    1.005003
Name: params, dtype: float64
```


## 错误与支撑类型

### `WestataError`

**Stata 指令:** `(no Stata equivalent -- an exception base class)`

本包所有专有失败的基类。捕获它即可一次性覆盖整个家族：`ConsistencyError`、`ConvergenceError`、`WeightError`、`FormulaError` 与 `UnsupportedError` 都是它的子类，因此只想把本包自身的拒绝与 numpy/pandas 的错误区分开的调用者，捕获这一个名字即可。它不会捕获对普通错误参数抛出的 `ValueError`——但它的两个子类 `ConsistencyError` 与 `FormulaError` 本身就是 `ValueError`，因此 `except WestataError` 会捕获所有 VCE 与公式拒绝，而一般类型错误仍会逃出。

**示例**

```python
[c.__name__ for c in (ws.ConsistencyError, ws.ConvergenceError, ws.WeightError, ws.FormulaError, ws.UnsupportedError) if issubclass(c, ws.WestataError)]
```

**输出**

```text
['ConsistencyError', 'ConvergenceError', 'WeightError', 'FormulaError', 'UnsupportedError']
```

### `ConsistencyError`

**Stata 指令:** `(no Stata equivalent -- Stata refuses with return codes such as r(498) or r(2000))`

当结果无法保证与 Stata 一致时抛出，本包选择拒绝，而不是返回一个它知道可能偏离的数字。这是刻意的失败通道：聚类数少于两个的聚类 VCE、不可识别的 IV 模型、参数个数相同的两个模型之间的 `lrtest`、`pweight` 拟合配非稳健协方差。消息会说明哪里不一致，因此该拒绝是可审计的而非莫名的。它同时刻意是 `ValueError`：`except ValueError` 仍能捕获它，而 `except WestataError` 现在也能捕获 VCE 的拒绝——正是这两个基类，使同一个用户错误在 OLS、logit 与各 IV 估计器上只对应一个异常类型，而不是两个。

**示例**

```python
msg = None
try:
    r = ws.Regress.from_formula('y ~ x1', base).fit(cov_type='cluster', cov_kwds={'groups': np.zeros(len(base), dtype=int)})
except ws.WestataError as exc:
    msg = (type(exc).__name__, isinstance(exc, ValueError))
msg
```

**输出**

```text
('ConsistencyError', True)
```

**注意:** `cov_kwds` 的键名并不统一：OLS 与各 ML 估计器用 `{'groups': 标签}`，而各 IV 估计器用 `{'clusters': 标签}`，会把 `groups` 当作多余条目拒绝。请按所使用估计器的文档传键，否则你拿到的错误将关于 kwds 名称而非你的聚类。

### `ConvergenceError`

**Stata 指令:** `(no Stata equivalent -- Stata reports `convergence not achieved` and returns estimates, r(430))`

当迭代估计器未收敛、且调用者通过 `strict=True` 要求硬失败时抛出。默认是 `strict=False`，此时仍返回估计值并记录 `converged=False`，与 Stata 报告未收敛却保留估计值的行为一致。当未收敛的估计比没有估计更糟时，请传 `strict=True`。

**示例**

```python
msg = None
try:
    ws.Logit.from_formula('yb ~ x1 + x2', base).fit(maxiter=1, strict=True)
except ws.ConvergenceError as exc:
    msg = str(exc)
msg
```

**输出**

```text
logit: optimiser did not converge after 1 iterations; estimates may be unreliable
```

### `FormulaError`

**Stata 指令:** `(no Stata equivalent -- Stata raises r(111) for an unknown variable)`

当模型公式无法在给定数据上求值时抛出：未知列、畸形项、不存在的因子。它把 patsy 自身的错误包装成普通异常，而不让 `PatsyError` 逃出，因为 patsy 会在回溯帧中保留命名空间对象，若干格式化器（包括 pytest 的）在自省它时会失败，从而掩盖真正的消息。与 `ConsistencyError` 一样，它既是 `WestataError` 的子类也是 `ValueError` 的子类，因此通用的参数错误处理仍能捕获它。

**示例**

```python
msg = None
try:
    ws.Regress.from_formula('y ~ nosuchcolumn', base)
except ws.FormulaError as exc:
    msg = str(exc).splitlines()[0]
msg
```

**输出**

```text
cannot evaluate formula 'y ~ nosuchcolumn': Error evaluating factor: NameError: name 'nosuchcolumn' is not defined
```

### `UnsupportedError`

**Stata 指令:** `(no Stata equivalent -- this means Stata CAN do it and westata cannot yet)`

当某项能力在 Stata 中存在但本包尚未实现时抛出——与 `ConsistencyError` 的区别很重要。它同时是 `NotImplementedError` 的子类，因此未知的 predict 类型、或 Stata 支持而本包未实现的 `estat` 子命令，会作为明确的缺口而非静默错误的数字抵达调用者。消息会说明请求了什么、以及实际可用什么。

**示例**

```python
msg = None
try:
    ws.Logit.from_formula('yb ~ x1', base).fit().predict(kind='zzz')
except ws.UnsupportedError as exc:
    msg = str(exc)
msg
```

**输出**

```text
predict: 'logit' supports ('xb', 'stdp', 'pr', 'residuals', 'score'); got 'zzz'
```

### `WeightError`

**Stata 指令:** `(no Stata equivalent -- Stata raises r(402) or r(401) for a bad weight)`

当 Stata 权重设定缺失、不受支持或含义不明时抛出：未知权重类型、负权重、缺失权重、权重和为零，或提供了 `weights` 却未给 `weight_type`（反之亦然）。权重在构建模型时一次性校验，因此错误会点明有问题的条件，而不会之后以协方差中的 NaN 形式浮现。

**示例**

```python
msg = None
try:
    ws.normalize_weights(np.array([1.0, -1.0]), 'aweight')
except ws.WeightError as exc:
    msg = str(exc)
msg
```

**输出**

```text
None
```

### `ExpListError`

**Stata 指令:** `(no Stata equivalent -- Stata's exp_list parser reports r(198))`

当文本不符合 Stata 的 `exp_list` 语法，或某个统计量引用了不存在的已存结果时抛出。它是 `ValueError` 的子类。两类失败在消息中被区分开：语法错误会引用有问题的文本与偏移量，而无法解析的统计量会列出实际可用的键——这正是让“只存 `r(N)` 的命令之后写 `r(mean)`”可诊断的原因。

**示例**

```python
msg = None
try:
    ws.parse_exp_list('(((')
except ws.ExpListError as exc:
    msg = str(exc)
msg
```

**输出**

```text
unbalanced parentheses in '((('
```

### `PackageNotFoundError`

**Stata 指令:** `(no Stata equivalent -- an importlib.metadata exception, re-exported)`

当找不到某发行版的元数据时由 `importlib.metadata` 抛出的异常。此处重新导出，使调用者无需自己导入 `importlib.metadata`；`westata.__version__` 也以它为回退：未安装而直接运行源码树时没有发行版元数据，版本号于是取字面回退值而非抛错。它本身不是 `WestataError`——它是标准库的 `ImportError` 子类。

**示例**

```python
(ws.PackageNotFoundError.__module__, issubclass(ws.PackageNotFoundError, ImportError))
```

**输出**

```text
('importlib.metadata', True)
```

**注意:** 由于它是 `importlib.metadata` 的类而非本包的异常，`except ws.WestataError` 捕不到它。请直接捕获 `ws.PackageNotFoundError` 或 `ImportError`。

### `StoredResults`

**Stata 指令:** `r(), e(), _b[] and _se[] -- the four tables a replicate leaves behind`

单次重复所运行命令留下的已存结果，是一个冻结 dataclass，含四个映射字段：`r` 与 `e` 存放标量，`b` 与 `se` 按名称存放系数。它们正好是 Stata 的 `exp_list` 能触及的四张表，这也是 bootstrap 或置换统计量针对该对象编写的原因。`lookup(table, key)` 返回浮点数，条目缺失时抛 `ExpListError` 并列出可用的键。

**签名**

```python
ws.StoredResults(r: 'Mapping[str, float]' = <factory>, e: 'Mapping[str, float]' = <factory>, b: 'Mapping[str, float]' = <factory>, se: 'Mapping[str, float]' = <factory>) -> None
```

**示例**

```python
s = ws.StoredResults(r={'mean': 1.5}, e={'N': 200.0})
ws.parse_exp_list('(n=e(N)) (m=r(mean))').evaluate(s)
```

**输出**

```text
{'n': 200.0, 'm': 1.5}
```

### `WeightSpec`

**Stata 指令:** `[fw=], [aw=], [pw=], [iw=] -- the parsed weight specification`

由 `normalize_weights` 从权重数组与 Stata 权重类型生成的、已归一化的权重及估计器所需的元数据。字段：`weights`（已按该类型规则归一化）、`weight_type`、`effective_n`（用于自由度的样本量）、`implies_robust`（对 `pweight` 为真，因为 Stata 的 `[pw=w]` 蕴含 `vce(robust)`）、`n_obs`（行数而非有效样本量）。它是冻结 dataclass，估计器无法在校验后悄悄改写该设定。

**签名**

```python
ws.WeightSpec(weights: 'np.ndarray', weight_type: 'str', effective_n: 'float', implies_robust: 'bool', n_obs: 'int', dropped: 'int' = 0, kept: 'np.ndarray | None' = None) -> None
```

**示例**

```python
ws.normalize_weights(np.array([1.0, 2.0, 3.0, 4.0]), 'pweight')
```

**输出**

```text
WeightSpec(weights=array([0.4, 0.8, 1.2, 1.6]), weight_type='pweight', effective_n=4.0, implies_robust=True, n_obs=4, dropped=0, kept=None)
```

### `WEIGHT_TYPES`

**Stata 指令:** `[fw=], [aw=], [pw=], [iw=]`

凡是接受权重之处都接受的四个 Stata 权重类型名，以元组给出：`fweight`、`aweight`、`pweight`、`iweight`。含义即 `[U] 20.24` 所述：频数权（整数重复计数，样本实际为 `sum(w)`）、解析/精度权（缩放至和等于 `N`，估计上按频数权使用）、抽样权（点估计同 `aweight`，但方差必须用线性化三明治——`[pw=w]` 蕴含 `vce(robust)`）、重要性权（按频数权使用且不归一化）。读者最常弄错的是：`fweight` 与 `aweight` 点估计相同、只差在自由度，而 `pweight` 才是改变方差的那一个。

**示例**

```python
ws.WEIGHT_TYPES
```

**输出**

```text
('fweight', 'aweight', 'pweight', 'iweight')
```

### `SSC`

**Stata 指令:** `the `, ssc(...)` style choices behind vce()'s small-sample corrections`

Stata 风格的小样本修正设定，为冻结 dataclass：`adj` 施加 `N/(N-K)` 自由度修正，`cluster_adj` 在 `adj` 之上再施加 `G/(G-1)` 聚类修正，`df` 选择 t/z 自由度遵循的约定（默认 `"stata"`，即遵循对应 Stata 命令自身的默认）。每个字段都默认为 Stata 的选择，因此接受 `ssc=` 的估计器在调用者另行指定前表现与 Stata 一致。

**签名**

```python
ws.SSC(adj: 'bool' = True, cluster_adj: 'bool' = True, df: 'str' = 'stata') -> None
```

**示例**

```python
ws.SSC(adj=False)
```

**输出**

```text
SSC(adj=False, cluster_adj=True, df='stata')
```

### `VceMatrix`

**Stata 指令:** `estat vce / estat vce, correlation`

打印出来的系数协方差距阵（或相关阵）。三个字段：`names`（按 Stata 拼写的行列标签）、`values`（完整对称矩阵的 DataFrame——机器可读接口）、`kind`（`"covariance"` 或 `"correlation"`）。`str(...)` 按 Stata 的方式只渲染下三角，`to_frame()` 返回完整对称矩阵。行序与系数表一致，`_cons` 在最后。

**签名**

```python
ws.VceMatrix(names: 'Sequence[str]', values: 'np.ndarray', kind: 'str', model_label: 'str' = '', response_label: 'str' = '', group: 'str' = '') -> 'None'
```

**示例**

```python
ws.estat_vce(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Covariance matrix of coefficients of regress model

        e(V) |         x1          x2       _cons 
-------------+-----------------------------------
          x1 |  .00525206                         
          x2 |  .00002056   .00559838             
       _cons | -.00030246   -.0003569    .0055396
```

**注意:** 当 `kind == "correlation"` 时，对角线按 Stata 的打印方式置为 0——在那张表里变量不“与自身相关”。要取真实的对角线（其值为 1）请读 `values`。

### `ParsedExpressionList`

**Stata 指令:** `(the parsed form of an exp_list -- what Stata's parser builds internally)`

解析后的 Stata `exp_list`，可直接对单次重复的已存结果求值。它持有 `groups`（统计量组的元组，带标签的组保留其标签），并提供 `names`（展平后的统计量名，有标签的组加 `label:` 前缀）与 `evaluate(results)`——后者通过解析 `StoredResults` 中的 `r()`、`e()`、`_b[]`、`_se[]` 查表，把每个名字映射为浮点数。它是冻结 dataclass：解析产生一个值，而非可变构建器。

**签名**

```python
ws.ParsedExpressionList(groups: 'tuple[StatisticGroup, ...]') -> None
```

**示例**

```python
ws.parse_exp_list('(mean=r(mean)) (sd=r(sd))').names
```

**输出**

```text
['mean', 'sd']
```

### `WaldTest`

**Stata 指令:** `test x1 = 0`

对线性假设 `Rb = r` 的单次 Wald 检验，按 Stata 的方式渲染。字段：`statistic`（卡方推断时为 `W`，F 推断时为 `W/q`）、`df`（分子的 `q`）、`df_denom`（F 形式的分母，卡方形式为 `None`）、`pvalue`、`distribution`（`"F"` 或 `"chi2"`）与 `constraint`（被检验内容的可读说明，打印在统计量上方）。采用 F 还是卡方形式取决于模型的 `dist`，因此 logit 拟合给卡方、OLS 拟合给 F。

**签名**

```python
ws.WaldTest(statistic: 'float', df: 'float', df_denom: 'float | None', pvalue: 'float', distribution: 'str', constraint: 'str') -> None
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.test('x1 = 0')
```

**输出**

```text

 ( 1)  x1 = 0

       F(  1,   197) =  134.55
            Prob > F =    0.0000
```

**注意:** `to_dict()` 给出 Stata 的 `r()` 名称：统计量以其自身分布的名字出现（`F` 或 `chi2`），因此在卡方检验之后读 `r(F)` 会找不到——这是对的，因为 Stata 在那里存的是 `r(chi2)`。

### `LincomResults`

**Stata 指令:** `lincom x1 - x2`

参数的一个线性组合，形态与 Stata 的 `lincom` 输出一致。字段：`estimate`、`std_err`、`statistic`、`pvalue`、`ci_lower`、`ci_upper`、`distribution`（`"t"` 或 `"z"`）、`df`（基于 z 的拟合为 `None`，它确实没有自由度）、`expression`（所写假设），以及 `eform` 与 `label`。标准误由 `weights @ b` 上的 delta 方法给出，使用与系数表相同的协方差。

**签名**

```python
ws.LincomResults(estimate: 'float', std_err: 'float', statistic: 'float', pvalue: 'float', ci_lower: 'float', ci_upper: 'float', distribution: 'str', df: 'float | None', expression: 'str', eform: 'bool' = False, eform_label: 'str' = '', label: 'str' = '', response_name: 'str' = '', level: 'float' = 0.95) -> None
```

**示例**

```python
r = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r.lincom('x1 - x2')
```

**输出**

```text

 ( 1)  x1 - x2 = 0

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
         (1) |   1.352732   .1039679    13.01   0.000     1.147699    1.557764
------------------------------------------------------------------------------
```

**注意:** 对基于 z 的拟合，`to_dict()` 省略 `df`，而不是报 0 或 None，因为 Stata 在这种情况下不存 `r(df)`；统计量相应地以 `t` 或 `z` 出现。

### `IcResults`

**Stata 指令:** `estat ic`

单个已拟合模型的 `estat ic` 表。字段：`n`、`ll_null`、`ll_model`、`df`（前四列，对应 Stata 的 `r(S)` 布局）、四个准则 `aic`、`bic`、`aicc`、`caic`，以及 `model`（`Model` 列中的命令名）。缺失的统计量按 Stata 的方式打印为 `.` 而非 `nan`。对自身不存信息准则的 `regress` 来说，这才是正确的入口。

**签名**

```python
ws.IcResults(*, n: 'float', ll_null: 'float', ll_model: 'float', df: 'float', aic: 'float', bic: 'float', aicc: 'float', caic: 'float', model: 'str' = '', mode: 'str' = 'default') -> 'None'
```

**示例**

```python
ws.estat_ic(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Akaike's information criterion and Bayesian information criterion

-----------------------------------------------------------------------------
       Model |          N   ll(null)  ll(model)      df        AIC        BIC
-------------+---------------------------------------------------------------
           . |        200  -357.2327  -291.7997       3   589.5994   599.4944
-----------------------------------------------------------------------------
Note: BIC uses N = number of observations. See [R] IC note.
```

### `VifResults`

**Stata 指令:** `estat vif`

线性拟合的方差膨胀因子表。字段：`names`（按报告顺序排列的回归元，除非 `nosort=True`，否则按 VIF 降序排序）、数组形式的 `vif` 与其倒数 `tolerance`，以及 `mean_vif`。`to_frame()` 返回 DataFrame 形式的表，`to_dict()` 给出以变量名为键的 Stata `r(vif_#)` 标量。仅对线性族有定义：辅助回归按构造就是普通最小二乘。

**签名**

```python
ws.VifResults(names: 'Sequence[str]', vif: 'Sequence[float]', mean_vif: 'float') -> 'None'
```

**示例**

```python
ws.estat_vif(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

    Variable |       VIF       1/VIF  
-------------+----------------------
          x1 |      1.00    0.999986
          x2 |      1.00    0.999986
-------------+----------------------
    Mean VIF |      1.00
```

### `MarginsResults`

**Stata 指令:** `margins, dydx(x1)`

`margins` 表的一行及其协方差。字段：`label`（行标签）、`estimate`、`std_err`、`statistic`、`pvalue`、`ci_lower`、`ci_upper` 与 `prediction`（所用的预测类型）。标准误是 delta 方法值：响应族有闭式解处用解析梯度，其余用自适应数值梯度。`to_dict()` 展平为 Stata `r(table)` 的行标签。

**签名**

```python
ws.MarginsResults(label: 'str', estimate: 'float', std_err: 'float', statistic: 'float', pvalue: 'float', ci_lower: 'float', ci_upper: 'float', prediction: 'str' = '', title: 'str' = '', nobs: 'float' = nan, vce_label: 'str' = '', expression: 'str' = '', variables: 'tuple[str, ...]' = (), column_label: 'str' = '', stat_label: 'str' = 'z', at_means: 'tuple[tuple[str, float, bool], ...]' = (), noatlegend: 'bool' = False, level: 'float' = 0.95, nose: 'bool' = False) -> None
```

**示例**

```python
ws.margins(ws.Logit.from_formula('yb ~ x1 + x2', base).fit(), dydx='x1')
```

**输出**

```text

Average marginal effects                                   Number of obs = 200
Model VCE: OIM

Expression: Pr(yb), predict()
dy/dx wrt:  x1

------------------------------------------------------------------------------
             |            Delta-method
             |      dy/dx   std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .1226231   .0311214     3.94   0.000     .0616263    .1836198
------------------------------------------------------------------------------
```

**注意:** `to_dict()` 一律把统计量行标为 `t`，因为该对象不携带分布标志；logit 之后 Stata 会标为 `z`。当标签本身重要时请用 `str(...)`。

### `GofResults`

**Stata 指令:** `estat gof (after poisson)`

Poisson 拟合优度表：一个偏差（似然比）检验与一个 Pearson 检验，各带上尾卡方 p 值。字段：`deviance`、`deviance_pvalue`、`pearson`、`pearson_pvalue`、`df`（`e(N) - e(df_m) - 1`，两者共用）。Stata 仅对 `poisson` 定义 `estat gof`；`nbreg` 不设 `e(estat_cmd)`，因此在那里请求会抛 `NotImplementedError`，而不会返回编造的统计量。

**签名**

```python
ws.GofResults(*, deviance: 'float', deviance_pvalue: 'float', pearson: 'float', pearson_pvalue: 'float', df: 'float') -> 'None'
```

**示例**

```python
ws.estat_gof(ws.Poisson.from_formula('ycnt ~ x1', base).fit())
```

**输出**

```text

Deviance goodness-of-fit           =   227.201
Prob > chi2(198)                   =    0.0758

Pearson goodness-of-fit            =   187.551
Prob > chi2(198)                   =    0.6918
```

### `ClassificationResults`

**Stata 指令:** `estat classification`

`estat classification` 的 2x2 表及其九个百分比。字段：`table`（3x3 DataFrame，行为 `+`/`-`/`Total`，列为 `D`/`~D`/`Total`）、`cutoff`（概率阈值），以及 Stata 以 `r(P_*)` 返回的各项比率：`percent_correct`、`sensitivity`、`specificity`、`false_positive_rate`、`false_negative_rate`、`positive_predictive_value`、`negative_predictive_value`、`false_positive_classified`、`false_negative_classified`。注意两类“错误率”的条件不同——一类以真实类别为条件，另一类以判定的类别为条件。

**签名**

```python
ws.ClassificationResults(*, table: 'pd.DataFrame', cutoff: 'float', percent_correct: 'float', sensitivity: 'float', specificity: 'float', false_positive_rate: 'float', false_negative_rate: 'float', positive_predictive_value: 'float', negative_predictive_value: 'float', false_positive_classified: 'float', false_negative_classified: 'float', model_label: 'str' = '', depvar: 'str' = '') -> 'None'
```

**示例**

```python
r = ws.estat_classification(ws.Logit.from_formula('yb ~ x1 + x2', base).fit())
(r.cutoff, r.percent_correct)
```

**输出**

```text
(0.5, 62.0)
```

### `HetTestResults`

**Stata 指令:** `estat hettest`

Breusch-Pagan / Cook-Weisberg 异方差检验。字段：`method`（`"normal"`、`"iid"` 或 `"fstat"`）、`statistic`、`df`、`pvalue`、`df_denom`（仅 `method="fstat"` 时）与 `variables`（辅助回归所用的回归元——为空表示使用了拟合值，这是未给变量列表时 Stata 的默认）。与 Stata 一致，在稳健或聚类 VCE 之后以及 pweight 数据上它会拒绝。

**签名**

```python
ws.HetTestResults(*, method: 'str', statistic: 'float', df: 'float', pvalue: 'float', df_denom: 'float | None' = None, variables: 'Sequence[str]' = (), label: 'str' = '', plural: 'bool' = False) -> 'None'
```

**示例**

```python
ws.estat_heteroskedasticity_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Breusch–Pagan/Cook–Weisberg test for heteroskedasticity 
Assumption: Normal error terms
Variable: Fitted values of y

H0: Constant variance

    chi2(1) =   0.27
Prob > chi2 = 0.6006
```

### `ImTestResults`

**Stata 指令:** `estat imtest`

Cameron & Trivedi 的信息矩阵检验分解，可选附带 White 原始检验。字段：`heteroskedasticity`、`skewness`、`kurtosis` 及其自由度 `df_heteroskedasticity`、`df_skewness`、`df_kurtosis`；`total` 与 `df_total`（三者之和）；以及 `white`、`white_df`、`white_pvalue`——除非请求了 `white=True`，否则为 `None`。

**签名**

```python
ws.ImTestResults(*, heteroskedasticity: 'float', skewness: 'float', kurtosis: 'float', df_heteroskedasticity: 'float', df_skewness: 'float', df_kurtosis: 'float', white: 'float | None' = None, white_df: 'float | None' = None) -> 'None'
```

**示例**

```python
ws.estat_information_matrix_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Cameron & Trivedi's decomposition of IM-test

--------------------------------------------------
              Source |       chi2     df         p
---------------------+----------------------------
  Heteroskedasticity |       0.85      5    0.9737
            Skewness |       1.19      2    0.5526
            Kurtosis |       2.04      1    0.1535
---------------------+----------------------------
               Total |       4.07      8    0.8503
--------------------------------------------------
```

### `OvTestResults`

**Stata 指令:** `estat ovtest`

Ramsey 的 RESET 遗漏变量检验。字段：`statistic`（F 统计量）、`df` 与 `df_denom`（分子与分母自由度）、`pvalue`，以及 `omitted`（对被取幂对象的可读描述，与 Stata 的 `Omitted:` 行一致）。默认路径是 Stata 的 `freset`，未给 `rhs` 时它就走这条路径。 另有 `dropped`：辅助回归无法识别的列，按 Stata 自己的顺序排列（用户变量在生成的幂次之前），每项对应表格上方一行 `note: <name> omitted because of collinearity.`；默认路径不会产生它，因为单个拟合值向量不可能与某个回归元重复。

**签名**

```python
ws.OvTestResults(*, statistic: 'float', df: 'float', df_denom: 'float', pvalue: 'float', omitted: 'str', dropped: 'Sequence[str]' = (), ambiguous: 'bool' = False) -> 'None'
```

**示例**

```python
ws.estat_omitted_variables_test(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
```

**输出**

```text

Ramsey RESET test for omitted variables
Omitted: Powers of fitted values of y

H0: Model has no omitted variables

F(3, 194) =   0.58
 Prob > F = 0.6277
```

### `EndogenousResults`

**Stata 指令:** `estat endogenous`

IV 拟合的 Durbin 与 Wu 内生性检验。字段：`durbin`、`durbin_pvalue`（Durbin 卡方，`df` 等于被检验的内生回归元个数）、`wu`、`wu_pvalue`、`wu_df`、`wu_df_denom`（Wu 的 F 及其两个自由度），以及 `tested`（所覆盖的内生回归元名称）。拒绝意味着该回归元内生，因此同方程上的 OLS 会不一致。

**签名**

```python
ws.EndogenousResults(*, durbin: 'float', durbin_pvalue: 'float', wu: 'float', wu_pvalue: 'float', wu_df: 'float', wu_df_denom: 'float', tested) -> 'None'
```

**示例**

```python
iv = ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3]', base).fit()
ws.estat_endogenous(iv)
```

**输出**

```text

  Tests of endogeneity
  H0: Variables are exogenous

  Durbin (score) chi2(1)          =  1.64391  (p = 0.1998)
  Wu-Hausman F(1,196)             =  1.62438  (p = 0.2040)
```

### `FirstStageResults`

**Stata 指令:** `estat firststage`

IV 拟合的第一阶段诊断：每个内生回归元一行，外加一个总体 F。字段：`endog`（按报告顺序的名称）、`r2` 与 `adj_r2`（内生回归元对全部外生变量回归）、`partial_r2`（残差化后的内生回归元对残差化后的排除工具变量回归）、`f`、`df_num`、`df_denom`、`pvalue`（排除工具变量的联合检验），以及 `shea`、`shea_adj`（仅在内生回归元多于一个时计算，因为只有一个时它们与 `partial_r2` 相同）。

**签名**

```python
ws.FirstStageResults(*, endog: 'Sequence[str]', r2: 'Sequence[float]', adj_r2: 'Sequence[float]', partial_r2: 'Sequence[float]', f: 'Sequence[float]', df_num: 'Sequence[float]', df_denom: 'Sequence[float]', pvalue: 'Sequence[float]', shea: 'Sequence[float] | None' = None, shea_adj: 'Sequence[float] | None' = None, mineig: 'float | None' = None, mineigcv: 'Any' = None, show_all: 'bool' = False, force_nonrobust: 'bool' = False, robust_vce: 'bool' = False) -> 'None'
```

**示例**

```python
iv = ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3]', base).fit()
ws.estat_first_stage(iv)
```

**输出**

```text

  First-stage regression summary statistics
  --------------------------------------------------------------------------
               |            Adjusted      Partial
      Variable |   R-sq.       R-sq.        R-sq.      F(1,197)   Prob > F
  -------------+------------------------------------------------------------
            x2 |  0.0008     -0.0093       0.0008      0.159849    0.6897
  --------------------------------------------------------------------------


  Minimum eigenvalue statistic = 0.159849    

  Critical Values                      # of endogenous regressors:    1
  H0: Instruments are weak             # of excluded instruments:     1
  ---------------------------------------------------------------------
                                     |    5%     10%     20%     30%
  2SLS relative bias                 |         (not available)
  -----------------------------------+---------------------------------
                                     |   10%     15%     20%     25%
  2SLS size of nominal 5% Wald test  |  16.38    8.96    6.66    5.53
  LIML size of nominal 5% Wald test  |  16.38    8.96    6.66    5.53
  ---------------------------------------------------------------------
```

### `OverIdResults`

**Stata 指令:** `estat overid`

IV 拟合的过度识别约束检验。字段：`statistic`、`df`（过度识别约束个数）与 `pvalue`；`basmann` 与 `basmann_pvalue`，即有限样本变体 `Sargan*(N-k)/(N-Sargan)`，对 GMM 为 `None`；以及 `test`，为 `"Sargan"`（2SLS 与 LIML）或 `"Hansen J"`（GMM）。恰好识别的模型没有可检验的约束，会被拒绝，而不是报成统计量为零。

**签名**

```python
ws.OverIdResults(*, statistic: 'float', df: 'float', pvalue: 'float', test: 'str', basmann: 'float | None' = None, basmann_pvalue: 'float | None' = None) -> 'None'
```

**示例**

```python
iv = ws.IV2SLS.from_formula('y ~ x1 + [x2 ~ x3 + y1]', base).fit()
ws.estat_overidentification(iv)
```

**输出**

```text

  Tests of overidentifying restrictions:

  Sargan (score) chi2(1) = .00297725  (p = 0.9565)
  Basmann chi2(1)        = .00291775  (p = 0.9569)
```

### `LRTestResults`

**Stata 指令:** `lrtest unrestricted restricted`

受限模型与非受限模型之间的似然比检验。字段：`statistic`（`2 (lnL_unrestricted - lnL_restricted)`）、`df`（参数个数之差，始终为正，因为参数个数相同的两个模型会按 Stata 的 `r(498)` 被拒绝）、`pvalue`（`P > chi2(df)`，统计量为负时按 Stata 的打印恰为 1.0），以及 `ll_unrestricted`、`ll_restricted`——保留它们以便无需重新拟合即可审计该数值。

**签名**

```python
ws.LRTestResults(statistic: 'float', df: 'float', pvalue: 'float', ll_unrestricted: 'float', ll_restricted: 'float', restricted_name: 'str' = '', unrestricted_name: 'str' = '', df_override: 'float | None' = None, show_stats: 'bool' = False, k_unrestricted: 'float' = nan, k_restricted: 'float' = nan, ll_null_unrestricted: 'float' = nan, nobs: 'float' = nan) -> None
```

**示例**

```python
u = ws.Logit.from_formula('yb ~ x1 + x2', base).fit()
r = ws.Logit.from_formula('yb ~ x1', base).fit()
u.lrtest(r)
```

**输出**

```text
Likelihood-ratio test
Assumption: logit nested within logit
LR chi2(1) = 0.79
Prob > chi2 = 0.3731
```

### `HausmanResults`

**Stata 指令:** `hausman fe re`

Hausman 设定检验：`(b_c - b_e)' [V_c - V_e]^-1 (b_c - b_e)`。字段：`statistic`、`df`（实际参与比较的系数个数，不含常数项）、`pvalue`（`P > chi2(df)`），以及 `excluded`（两个模型中不同时存在、因而不可比较的参数——这是本包增加的诊断，不是 `r()` 标量）。拒绝意味着有效估计量不一致，应改用一致估计量。

**签名**

```python
ws.HausmanResults(statistic: 'float', df: 'float', pvalue: 'float', excluded: 'list[str]' = <factory>, names: 'list[str]' = <factory>, consistent: 'np.ndarray | None' = None, efficient: 'np.ndarray | None' = None, standard_errors: 'np.ndarray | None' = None, consistent_label: 'str' = '', efficient_label: 'str' = '', consistent_command: 'str' = '', efficient_command: 'str' = '', tested_count: 'int | None' = None, not_positive_definite: 'bool' = False) -> None
```

**示例**

```python
fe = ws.PanelRegressFE.from_formula('ypanel ~ x1', base, entity='firm', time='year').fit()
re = ws.PanelRegressRE.from_formula('ypanel ~ x1', base, entity='firm', time='year').fit()
fe.hausman(re)
```

**输出**

```text

                 ---- Coefficients ----
             |      (b)          (B)            (b-B)     sqrt(diag(V_b-V_B))
             |       fe           re         Difference       Std. err.
-------------+----------------------------------------------------------------
          x1 |     .709774     .7287794       -.0190054        .0157648
------------------------------------------------------------------------------
                          b = Consistent under H0 and Ha; obtained from xtreg.
           B = Inconsistent under Ha, efficient under H0; obtained from xtreg.

Test of H0: Difference in coefficients not systematic

    chi2(1) = (b-B)'[(V_b-V_B)^(-1)](b-B)
            =   1.45
Prob > chi2 = 0.2280
```

**注意:** 差矩阵 `V_c - V_e` 在有限样本中可能奇异或出现负特征值；该检验只比较两个模型共有的系数，`df` 数的就是这些。


## 其他名称

### `AcTable`

**Stata 指令:** `ac (the returned table)`

Stata `ac` 背后的自相关表，可作为对象绘图或读取。它保存各阶的自相关估计以及 `level` 下的 Bartlett 置信带；带宽随阶数增大，因为它用的是自相关平方的累积和，而不是常数 `1/sqrt(n)`。这个逐渐变宽正是它与 `PacTable` 的区别。

**签名**

```python
ws.AcTable(lags: 'np.ndarray', values: 'np.ndarray', lower: 'np.ndarray', upper: 'np.ndarray', level: 'float' = 0.95) -> None
```

**示例**

```python
import numpy as np, westata as ws
series = np.sin(np.arange(200) / 5.0) + np.random.default_rng(1).normal(scale=0.3, size=200)
table = ws.ac_table(series, lags=5)
print(len(table.values), round(float(table.values[1]), 4))
```

**输出**

```text
None
```

### `AcprTable`

**Stata 指令:** `acprplot (the returned table)`

单个预测变量的增广成分加残差。形状与 `CprTable` 相同，但多加了 `b_j * (x_j - mean(x_j))` 修正，这正是 Stata `acprplot` 所画的。

**签名**

```python
ws.AcprTable(predictor: 'str', values: 'np.ndarray', component_plus_residual: 'np.ndarray', slope: 'float' = 0.0) -> None
```

**示例**

```python
from westata import AcprTable
import numpy as np
print(AcprTable('x', np.array([1.0]), np.array([0.2]), slope=0.5).predictor)
```

**输出**

```text
None
```

### `Areg`

**Stata 指令:** `areg y x1 x2, absorb(firm)`

吸收类别指示变量的线性回归 —— Stata 的 `areg`。它与 `reghdfe` 是**两个不同的命令**，不是同义词：`absorb=` 是必填项，标题栏为「Linear regression, absorbing indicators」并在第二行注明被吸收的变量，`e(predict)` 是 `areg_p`，而且——实质差别在这里——**它报告截距**。`reghdfe` 只报斜率，所以 `Areg` 会追加 `_cons`，即被吸收组效应的**按组容量加权**均值（不是等权均值：两者只在平衡面板上巧合相等）。估计量本身是同一个组内变换，因此系数与 `RegressHighDimFixedEffects` 一致；不同的是命令身份、常数项和小样本口径。`fit` 接受 `level=` 控制打印的置信区间，并支持 `vce(hc2)`/`vce(hc3)`——因为它自己构造了完整哑变量设计，能算出 `RegressHighDimFixedEffects` 拿不到的杠杆值。

**签名**

```python
ws.Areg(formula: 'str', data: 'pd.DataFrame', *, absorb: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, absorb_test: 'bool' = True, dfabsorb: 'bool' = False, noabsorb: 'bool | None' = None) -> 'None'
```

**`Areg.from_formula`**

```python
Areg.from_formula(formula: 'str', data: 'pd.DataFrame', *, absorb: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None, subset: 'Any' = None, absorb_test: 'bool' = True, noabsorb: 'bool | None' = None, dfabsorb: 'bool' = False, method: 'str | None' = None) -> "'Areg'"
```

**`Areg.fit`**

```python
Areg.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, level: 'float | None' = None, tolerance: 'float | None' = None, iterate: 'int | None' = None) -> 'StataResults'
```

**示例**

```python
ws.Areg.from_formula('y ~ x1', base, absorb='firm').fit().summary(style='stata')
```

**输出**

```text
Linear regression, absorbing indicators            Number of obs     =     200
Absorbed variable: firm                            No. of categories =      40
                                                   F(1, 159)         =   86.12
                                                   Prob > F          =  0.0000
                                                   R-squared         =  0.4928
                                                   Adj R-squared     =  0.3652
                                                   Root MSE          =  1.1531

------------------------------------------------------------------------------
           y | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .8095565   .0872367     9.28   0.000     .6372645    .9818486
       _cons |   .9742472   .0816927    11.93   0.000     .8129043     1.13559
F test of absorbed indicators: F(39, 159) = 1.095       Prob > F = 0.340
```

**注意:** `absorb=` 是必填项——不给它就等同于 `regress`。`_cons` 是被吸收组效应的**按组容量加权**均值；固定效应模型无法把常数与组效应分开识别，只有归一化能定住它，这里采用的是 areg 的归一化。聚类协方差的 CR1 因子用 `K = k_reported + (k_absorb - 1)`，而 `reghdfe` 用 `k_reported`：在 areg 的口径里被吸收的水平也消耗自由度。这个差别**在聚类维度与吸收维度的不同配对下并不一致**，所以只有 `e(rank)` 显示哑变量尚未计入时才施加修正。多路聚类时两个命令的因子是**结构不同**、不是差一个参数计数，因此在完整设计上重算，而不是缩放。`noabsorb=True` 跳过被吸收指示变量的 F 检验（Stata 的 `noabsorbtest`），此时 `e(F_absorb)`/`e(p_absorb)` 不存在。

### `AucResults`

**Stata 指令:** `estat auc after logit/probit`

`estat_auc` 返回的对象：ROC 曲线下面积（`area`）与计算所用的观测数（`n`）。用 `to_dict()` 取数；Stata 打印的是一行式表格而非整块，因此没有定义 `str()`。

**签名**

```python
ws.AucResults(*, area: 'float', n: 'int') -> 'None'
```

**示例**

```python
r = ws.estat_auc(ws.Logit.from_formula('yb ~ x1', base).fit())
print(round(r.area, 6))
```

**输出**

```text
None
```

### `AvPlotTable`

**Stata 指令:** `avplot (the returned table)`

单个 added-variable 图（Stata `avplot`）。两个轴都是残差：预测变量对其余预测变量回归的残差，以及响应对同一组回归的残差，这使它成为偏回归杠杆图，而不是原始变量的散点图。

**签名**

```python
ws.AvPlotTable(predictor: 'str', x: 'np.ndarray', y: 'np.ndarray', slope: 'float' = 0.0) -> None
```

**示例**

```python
from westata import AvPlotTable
import numpy as np
print(AvPlotTable('x', np.array([0.1]), np.array([-0.2]), slope=0.3).predictor)
```

**输出**

```text
None
```

### `AvPlotsTable`

**Stata 指令:** `avplots (the returned table)`

把全部 added-variable 图放在一个对象里。`panels` 按给定顺序为每个预测变量保存一个 `AvPlotTable`。

**签名**

```python
ws.AvPlotsTable(panels: 'tuple[AvPlotTable, ...]' = <factory>) -> None
```

**示例**

```python
from westata import AvPlotTable, AvPlotsTable
import numpy as np
panel = AvPlotTable('x', np.array([0.1]), np.array([0.2]), slope=0.3)
print(len(AvPlotsTable(panels=(panel,)).panels))
```

**输出**

```text
None
```

### `BgTestResults`

**Stata 指令:** `estat bgodfrey`

`estat_bgodfrey` 返回的对象，每个被检验的滞后阶一行：`to_frame()` 给出每行的滞后阶、卡方统计量与 p 值。

**签名**

```python
ws.BgTestResults(rows: 'tuple[BgTestRow, ...]', nobs: 'int', n_gaps: 'int' = 0, small: 'bool' = False, n_params: 'int' = 0) -> None
```

**示例**

```python
r = ws.estat_bgodfrey(ws.Regress.from_formula('y ~ x1', base).fit(), lags=[1, 2])
print(r.to_frame())
```

**输出**

```text
None
```

### `Breitung`

**Stata 指令:** `xtunitroot breitung (the class form)`

`breitung` 的类形式，与其他 `xtunitroot` 子检验一致。

**签名**

```python
ws.Breitung(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 0) -> 'None'
```

**`Breitung.from_formula`**

```python
Breitung.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 0) -> "'Breitung'"
```

**`Breitung.fit`**

```python
Breitung.fit(self, *, level: 'float | None' = None) -> 'BreitungResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 11) for t in range(1, 11)],
                     columns=['id', 't', 'y'])
model = ws.Breitung.from_variables(frame, 'y', 'id', 't')
print(round(float(model.fit().statistic), 4))
```

**输出**

```text
None
```

### `BreitungResults`

**Stata 指令:** `xtunitroot breitung (what it reports)`

`xtunitroot breitung` 报告的内容：归一化统计量与 p 值、面板数与期数、所选滞后阶数，以及传入的两个确定性项设定（`trend`/`noconstant`）。

**签名**

```python
ws.BreitungResults(statistic: 'float', pvalue: 'float', panels: 'int', periods: 'int', lags: 'int', trend: 'bool', noconstant: 'bool', test: 'str' = 'breitung') -> None
```

**示例**

```python
from westata import BreitungResults
result = BreitungResults(statistic=-1.25, pvalue=0.1056, panels=20, periods=20,
                         lags=1, trend=False, noconstant=False, test='breitung')
print(round(result.statistic, 2), result.panels)
```

**输出**

```text
None
```

### `ContrastResult`

**Stata 指令:** `contrast`

由 `LincomResult` 组成的列表（每个比较一行），同时携带 Stata 在方差分析块中打印的联合 Wald 检验：`term`、`fvalue`、`df`、`df_denom`、`pvalue`。`to_frame()` 给出逐比较的表格。

**签名**

```python
ws.ContrastResult(rows, *, term, fvalue, df, pvalue, df_denom)
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + C(firm)', base.assign(firm=base.firm % 3)).fit()
r = ws.contrast(fit, 'firm')
print(len(r))
```

**输出**

```text
None
```

### `ContrastResults`

**Stata 指令:** `statsmodels-style contrast result`

statsmodels 兼容层构造的对比结果对象。它**不是**本包的估计结果：携带 `statistic`、`pvalue`、`df_num`、`df_resid`、`hypotheses` 与 `summary()`，且刻意不提供 `params`/`bse` 向量。

**签名**

```python
ws.ContrastResults(*, statistic: 'float', pvalue: 'float', df_num: 'float', df_resid: 'float', use_t: 'bool', hypotheses: 'Sequence[str]', estimate: 'float', standard_error: 'float', param_names: 'Sequence[str]', distribution: 'str') -> 'None'
```

**示例**

```python
from westata.results.ecosystem import build_contrast
fit = ws.Regress.from_formula('y ~ x1', base).fit()
c = build_contrast(fit, 'x1 = 0')
print(round(c.pvalue, 6))
```

**输出**

```text
None
```

### `Correlogram`

**Stata 指令:** `estat corrgram`

`estat_correlogram` 返回的对象：每个滞后阶一行，含自相关、偏自相关及其 Q 统计量。`to_frame()` 给出表格，`to_dict()` 给出每行一个字典。

**签名**

```python
ws.Correlogram(rows: 'tuple[CorrelogramRow, ...]', n_gaps: 'int' = 0, noplot: 'bool' = False) -> None
```

**示例**

```python
r = ws.estat_correlogram(ws.Regress.from_formula('y ~ x1', base).fit(), lags=4)
print(r.to_frame())
```

**输出**

```text
None
```

### `CprTable`

**Stata 指令:** `cprplot (the returned table)`

单个预测变量的成分加残差。`y = b_j * x_j + residual`：该预测变量的拟合成分加上整个模型的残差。`AcprTable` 是增广版本，额外加上 `b_j * (x_j - mean(x_j))`；在有截距的 OLS 拟合下两者恰好相差这一项。

**签名**

```python
ws.CprTable(predictor: 'str', values: 'np.ndarray', component_plus_residual: 'np.ndarray', slope: 'float' = 0.0) -> None
```

**示例**

```python
from westata import CprTable
import numpy as np
table = CprTable('x', np.array([1.0, 2.0]), np.array([0.1, -0.1]), slope=0.5)
print(table.predictor, table.slope)
```

**输出**

```text
None
```

### `DFGLSResults`

**Stata 指令:** `dfgls`

`df_gls` 返回的对象：每个候选滞后阶一格（`to_frame()` 即 Stata 打印的表格），另有 `trend`（所跑的确定性情形）与 `variable`。

**签名**

```python
ws.DFGLSResults(cells: 'tuple[DFGLSCell, ...]', trend: 'bool', variable: 'str' = '', ers: 'bool' = False) -> None
```

**示例**

```python
r = ws.df_gls(base.y.to_numpy())
print(r.to_frame().head(3))
```

**输出**

```text
None
```

### `DurbinWatsonResults`

**Stata 指令:** `estat dwatson`

`estat_dwatson` 返回的对象：Durbin-Watson 统计量 `d`、自由度 `df`、样本量 `nobs`，以及 `n_gaps`（时间轴被迫跳过的缺失期数）。

**签名**

```python
ws.DurbinWatsonResults(d: 'float', df: 'float', nobs: 'int', n_gaps: 'int' = 0) -> None
```

**示例**

```python
r = ws.estat_dwatson(ws.Regress.from_formula('y ~ x1', base).fit())
print(round(r.d, 6))
```

**输出**

```text
None
```

### `EReturn`

**Stata 指令:** `ereturn list`

Stata 的 `e()` 块，表示为字典。结果对象用普通映射承载标量，本类型让 `result.e['N']` 这类取值可读，同时仍按 dict 行为工作。

**签名**

```python
ws.EReturn(mapping: 'Mapping[str, Any] | None' = None, /, **kwargs: 'Any') -> 'None'
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1', base).fit()
print(fit.e['N'], round(fit.e['r2'], 6))
```

**输出**

```text
None
```

### `EffectSizeResults`

**Stata 指令:** `estat esize`

`estat_effect_size` 返回的对象：`kind`（'eta2'/'epsilon2'/'omega2'）、`estimate`；对 eta-squared 还有按 `level`（分数，如 0.95）给出的置信界 `ci_lower`/`ci_upper`。

**签名**

```python
ws.EffectSizeResults(kind: 'str', estimate: 'float', ci_lower: 'float | None' = None, ci_upper: 'float | None' = None, level: 'float' = 0.95) -> None
```

**示例**

```python
r = ws.estat_effect_size(ws.Regress.from_formula('y ~ x1 + x2', base).fit())
print(round(r.estimate, 6))
```

**输出**

```text
None
```

### `EndogScoreResults`

**Stata 指令:** `estat endogenous (score form)`

`endog_score_test` 返回的对象。`to_dict()` 给出稳健得分统计量、自由度与 p 值；这是 Stata 在 VCE 为稳健或聚类时采用的形式。

**签名**

```python
ws.EndogScoreResults(*, statistic: 'float', df: 'float', test: 'str', lags: 'int | None' = None) -> 'None'
```

**示例**

```python
from westata.postestimation.endog_score import endog_score_test
print('see estat_endogenous for a runnable end-to-end example')
```

**输出**

```text
None
```

### `FcastResults`

**Stata 指令:** `fcast compute (what it returns)`

`fcast compute` 的产物：`values`、`standard_errors`、`lower`、`upper`，每个都是 `(steps, neqs)` 且按模型自身的变量顺序排列；另有 `to_frame()`，其列名与 Stata 创建的变量名一致。`plot()` 转发到 `fcast_graph`。

**签名**

```python
ws.FcastResults(names: 'list[str]', prefix: 'str', values: 'np.ndarray', standard_errors: 'np.ndarray', lower: 'np.ndarray', upper: 'np.ndarray', level: 'float', steps: 'int', dynamic_from: 'int | None' = None, differences: 'np.ndarray | None' = None, parameter_term_included: 'bool' = True) -> None
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 60
y1 = np.zeros(n)
y2 = np.zeros(n)
for t in range(1, n):
    y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
outcome = ws.VAR(pd.DataFrame({'y1': y1, 'y2': y2}), lags=2).fit().fcast('f_', step=2)
print(outcome.values.shape, len(outcome.names))
```

**输出**

```text
None
```

### `Fisher`

**Stata 指令:** `xtunitroot fisher (the class form)`

`fisher` 的类形式，与其他 `xtunitroot` 子检验一致。

**签名**

```python
ws.Fisher(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 1, method: 'str' = 'dfuller') -> 'None'
```

**`Fisher.from_formula`**

```python
Fisher.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 1, method: 'str' = 'dfuller') -> "'Fisher'"
```

**`Fisher.fit`**

```python
Fisher.fit(self, *, level: 'float | None' = None) -> 'FisherResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 11) for t in range(1, 11)],
                     columns=['id', 't', 'y'])
model = ws.Fisher.from_variables(frame, 'y', 'id', 't')
print(round(float(model.fit().inverse_chi_squared), 4))
```

**输出**

```text
None
```

### `FisherResults`

**Stata 指令:** `xtunitroot fisher (what it reports)`

Fisher 型检验中 Stata 打印的三个合并统计量：逆卡方（`inverse_chi_squared`）、逆正态（`inverse_normal`）与逆 logit（`inverse_logit`），各有自己的 p 值与自由度，并保留每个面板的 p 值。它们用不同加权回答同一问题，Stata 三个都报而不挑一个。

**签名**

```python
ws.FisherResults(inverse_chi_squared: 'float', inverse_chi_squared_pvalue: 'float', inverse_chi_squared_df: 'int', inverse_normal: 'float', inverse_normal_pvalue: 'float', inverse_logit: 'float', inverse_logit_pvalue: 'float', inverse_logit_df: 'int', panels: 'int', periods: 'int', per_panel_pvalues: 'tuple[float, ...]', test: 'str' = 'fisher') -> None
```

**示例**

```python
from westata import FisherResults
result = FisherResults(inverse_chi_squared=55.1, inverse_chi_squared_pvalue=0.01,
                       inverse_chi_squared_df=40, inverse_normal=-2.3,
                       inverse_normal_pvalue=0.02, inverse_logit=-2.1,
                       inverse_logit_pvalue=0.03, inverse_logit_df=40,
                       panels=20, periods=20, per_panel_pvalues=(0.1, 0.2), test='fisher')
print(round(result.inverse_chi_squared, 1), result.inverse_chi_squared_df)
```

**输出**

```text
None
```

### `GeneralizedNegBinRegress`

**Stata 指令:** `gnbreg`

异方差负二项回归（Stata `gnbreg`）。`nbreg` 只拟合**一个**离散参数；`gnbreg` 让 `ln(alpha)` 依赖协变量，故模型含一个均值方程与一个离散方程。实测（StataNow 19.5，400 行，`gnbreg y x, lnalpha(z)`）：均值方程的 `x` 为 `.3428465`、标准误 `.0524185`，本包逐位复现。

**签名**

```python
ws.GeneralizedNegBinRegress(endog: 'Any', exog: 'Any', dispersion_exog: 'Any', *, param_names: 'list[str] | None' = None, dispersion_names: 'list[str] | None' = None) -> 'None'
```

**`GeneralizedNegBinRegress.from_formula`**

```python
GeneralizedNegBinRegress.from_formula(formula: 'str', data: 'pd.DataFrame', *, lnalpha: 'Any' = None, subset: 'Any' = None) -> "'GeneralizedNegBinRegress'"
```

**`GeneralizedNegBinRegress.fit`**

```python
GeneralizedNegBinRegress.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'Any' = None, *, maxiter: 'int' = 500, tol: 'float' = 1e-10, strict: 'bool' = False, constraints: 'Any' = None, eform: 'bool' = False, het: 'Sequence[str] | None' = None, lrmodel: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 300
x = rng.normal(size=n)
z = rng.normal(size=n)
y = rng.poisson(np.exp(1.0 + 0.4 * x)).astype(float)
frame = pd.DataFrame({'y': y, 'x': x, 'z': z})
fitted = ws.GeneralizedNegBinRegress.from_formula('y ~ x', frame, lnalpha='z').fit()
print(round(float(fitted.params['x']), 6))
```

**输出**

```text
None
```

### `Hadri`

**Stata 指令:** `xtunitroot hadri (the class form)`

`hadri` 的类形式，与其他 `xtunitroot` 子检验一致，故 `Hadri.from_variables(...).fit()` 与 `Llc`、`Ips` 等用法相同。`hadri` 最初只作为函数加入，API 约定检查器把这种不对称视为不一致而非风格偏好。

**签名**

```python
ws.Hadri(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, robust: 'bool' = False, hac_lags: 'int | None' = None, kernel: 'str | None' = None) -> 'None'
```

**`Hadri.from_formula`**

```python
Hadri.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', trend: 'bool' = False, robust: 'bool' = False, hac_lags: 'int | None' = None) -> "'Hadri'"
```

**`Hadri.fit`**

```python
Hadri.fit(self, *, level: 'float | None' = None) -> 'HadriResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 11) for t in range(1, 11)],
                     columns=['id', 't', 'y'])
model = ws.Hadri.from_variables(frame, 'y', 'id', 't')
print(round(float(model.fit().statistic), 4))
```

**输出**

```text
None
```

### `HadriResults`

**Stata 指令:** `xtunitroot hadri (what it reports)`

`xtunitroot hadri` 报告的内容：归一化统计量及其 p 值、构造它的 LM，以及原假设的均值与方差（无趋势时为 `1/6` 与 `1/45`）。**原假设是平稳性**，故小 p 值意味着面板**有**单位根。

**签名**

```python
ws.HadriResults(statistic: 'float', pvalue: 'float', lm: 'float', null_mean: 'float', null_variance: 'float', panels: 'int', periods: 'int', trend: 'bool', robust: 'bool', test: 'str' = 'hadri') -> None
```

**示例**

```python
from westata import HadriResults
result = HadriResults(statistic=0.1652, pvalue=0.4344, lm=0.1716,
                      null_mean=1/6, null_variance=1/45, panels=25, periods=20,
                      trend=False, robust=False, test='hadri')
print(round(result.statistic, 4), round(result.null_mean, 6))
```

**输出**

```text
None
```

### `HarrisTzavalis`

**Stata 指令:** `xtunitroot ht (the class form)`

`harris_tzavalis` 的类形式，与其他 `xtunitroot` 子检验一致。

**签名**

```python
ws.HarrisTzavalis(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, constant: 'bool' = True, altt: 'bool' = False) -> 'None'
```

**`HarrisTzavalis.from_formula`**

```python
HarrisTzavalis.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', trend: 'bool' = False, constant: 'bool' = True, altt: 'bool' = False) -> "'HarrisTzavalis'"
```

**`HarrisTzavalis.fit`**

```python
HarrisTzavalis.fit(self, *, level: 'float | None' = None) -> 'HarrisTzavalisResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 11) for t in range(1, 11)],
                     columns=['id', 't', 'y'])
model = ws.HarrisTzavalis.from_variables(frame, 'y', 'id', 't')
print(round(float(model.fit().statistic), 4))
```

**输出**

```text
None
```

### `HarrisTzavalisResults`

**Stata 指令:** `xtunitroot ht (what it reports)`

`xtunitroot ht` 报告的内容：合并系数 `coefficient`、用于归一化的原假设均值与方差 `null_mean`/`null_variance`、模型设定 `model`，以及由此得到的统计量 `statistic` 与 p 值。

**签名**

```python
ws.HarrisTzavalisResults(statistic: 'float', pvalue: 'float', coefficient: 'float', null_mean: 'float', null_variance: 'float', panels: 'int', periods: 'int', model: 'int', test: 'str' = 'harris-tzavalis') -> None
```

**示例**

```python
from westata import HarrisTzavalisResults
result = HarrisTzavalisResults(statistic=-0.8, pvalue=0.2119, coefficient=0.92,
                               null_mean=1.0, null_variance=0.02,
                               panels=20, periods=20, model='constant', test='ht')
print(round(result.coefficient, 2), round(result.null_mean, 4))
```

**输出**

```text
None
```

### `IRF_GRAPH_STATISTICS`

**Stata 指令:** `irf graph`

`IRF_STATISTICS` 中 `var`（因而本包的 `VAR`）真正能提供的子集：`irf`、`oirf`、`cirf`、`coirf`、`fevd`。另外五个——`dm`、`cdm`、`sirf`、`csirf`、`sfevd`——Stata 的语法接受，但在 `var` 之后每个单元格都是 `.`，因为它们属于 ARDL/ECM 族或需要 `svar` 分解。请求它们会报错并指明所属模型。

**示例**

```python
ws.IRF_GRAPH_STATISTICS
```

**输出**

```text
('irf', 'oirf', 'cirf', 'coirf', 'fevd')
```

### `IRF_STATISTICS`

**Stata 指令:** `irf graph`

`irf graph` 语法接受的全部统计量，按 Stata 自己的顺序：`irf`、`oirf`、`dm`、`cirf`、`coirf`、`cdm`、`fevd`、`sirf`、`csirf`、`sfevd`（抄自 `_irf_stats.ihlp`）。共十个——但普通 `var` 只定义其中五个，这正是它与 `IRF_GRAPH_STATISTICS` 是两个名字的原因。

**示例**

```python
ws.IRF_STATISTICS
```

**输出**

```text
('irf', 'oirf', 'dm', 'cirf', 'coirf', 'cdm', 'fevd', 'sirf', 'csirf', 'sfevd')
```

### `IVSVAR`

**Stata 指令:** `ivsvar (the class form)`

`ivsvar` 的类形式，因此与其他估计器一样提供 `from_variables(...).fit()`。Stata 把内生变量块写成 varlist，故 `from_variables` 接受一个字符串。

**签名**

```python
ws.IVSVAR(frame: 'pd.DataFrame', target: 'str | Sequence[str]', instruments: 'str | Sequence[str]', *, lags: 'int' = 1, variables: 'Sequence[str] | None' = None, estimator: 'str' = 'gmm', scale: 'float' = 1.0, trend: 'str' = 'c') -> 'None'
```

**`IVSVAR.fit`**

```python
IVSVAR.fit(self, *, level: 'float | None' = None) -> 'IvSvarResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 150
y1 = np.zeros(n)
y2 = np.zeros(n)
proxy = np.zeros(n)
for t in range(1, n):
    shock = rng.normal()
    y1[t] = 0.6 * y1[t - 1] + 0.3 * shock + rng.normal(scale=0.5)
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + 0.5 * shock + rng.normal(scale=0.5)
    proxy[t] = shock + rng.normal(scale=0.2)
frame = pd.DataFrame({'y1': y1, 'y2': y2, 'proxy': proxy})
model = ws.IVSVAR.from_variables('y1 y2', 'y1', 'proxy', frame, lags=1)
print(model.fit().names)
```

**输出**

```text
None
```

### `ImpulseResponse`

**Stata 指令:** `irf table irf`

单条响应路径：步数、点估计，以及 delta 法的上下界。`at(step)` 返回指定步的三个值。

**签名**

```python
ws.ImpulseResponse(impulse: 'str', response: 'str', steps: 'tuple[int, ...]', values: 'tuple[float, ...]', lower: 'tuple[float, ...]', upper: 'tuple[float, ...]') -> None
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.varbasic(frame, 'dlny', lags=1, time='t')
print(ws.irf_table(fit).responses[0].at(1))
```

**输出**

```text
None
```

### `IrfResults`

**Stata 指令:** `varbasic dlny, lags(1) irf`

`varbasic` 的结果：系数、残差协方差、对数似然、信息准则，以及各方程的 Wald 统计量。

**签名**

```python
ws.IrfResults(names: 'list[str]', lags: 'int', nobs: 'int', sample_first: 'Any' = None, sample_last: 'Any' = None, sample_has_gap: 'bool' = False, coefficients: 'np.ndarray' = None, sigma: 'np.ndarray' = None, sigma_se: 'np.ndarray' = None, ll: 'float' = nan, aic: 'float' = nan, hqic: 'float' = nan, sbic: 'float' = nan, fpe: 'float' = nan, det_sigma: 'float' = nan, rmse: 'tuple[float, ...]' = (), r2: 'tuple[float, ...]' = (), chi2: 'tuple[float, ...]' = (), chi2_p: 'tuple[float, ...]' = (), parms: 'tuple[int, ...]' = (), responses: 'tuple[ImpulseResponse, ...]' = (), design: 'np.ndarray' = None, endog: 'np.ndarray' = None, sample_rows: 'tuple[int, ...]' = (), regressor_names: 'tuple[str, ...]' = (), lag_orders: "'int | tuple[int, ...]'" = 1) -> None
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.varbasic(frame, 'dlny', lags=1, time='t')
print(fit.ll)
```

**输出**

```text
None
```

### `IrfSeries`

**Stata 指令:** `irf table oirf`

`irf_graph` 所画的序列，只是不含绘图。`values` 对**全部五个**统计量都形如 `(step, response, impulse)`，因此整个模块共用一种索引约定；`lower`/`upper` 存放 Stata 提供的置信带（`fevd` 没有）。`statistic` 记录是哪个序列，`names` 是方程名，`steps` 是步长轴。`at(response, impulse)` 返回单条路径，`to_frame()` 返回 step/impulse/response/value 的长表（有置信带时一并给出）。`fevd` 是 Cholesky 方差分解，序列以 Stata 的全零第 0 步开头。

**签名**

```python
ws.IrfSeries(statistic: 'str', names: 'Sequence[str]', steps: 'tuple[int, ...]', values: 'np.ndarray', lower: 'np.ndarray | None' = None, upper: 'np.ndarray | None' = None, level: 'float' = 0.95) -> None
```

**示例**

```python
fit = ws.VAR(base[["y", "x1"]], lags=1).fit()
s = ws.irf_series(fit, statistic='coirf', periods=10)
print(s.values.shape)
print(s.at('y', 'x1'))
```

**输出**

```text
None
```

### `IrfStore`

**Stata 指令:** `irf set (the IRF file object)`

命名 IRF 结果集，对应 Stata 的 IRF 文件。Stata 为每个 `irf create NAME` 累积一个结果集直到文件清空；绘图时遍历每个名字，除非用 `irf()` 收窄。这个类在内存中做同样的事。

**签名**

```python
ws.IrfStore(entries: 'list[tuple[str, Any]]' = <factory>) -> None
```

**示例**

```python
from westata import IrfStore
print(len(IrfStore().entries))
```

**输出**

```text
None
```

### `IrfTable`

**Stata 指令:** `irf table irf`

渲染后的 `irf table` 区块。`responses` 中每个 (impulse, response) 组合对应一个 `ImpulseResponse`，含步数、点估计与上下界。

**签名**

```python
ws.IrfTable(responses: "'tuple[ImpulseResponse, ...]'", ci_level: 'str' = '95') -> None
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.varbasic(frame, 'dlny', lags=1, time='t')
print(ws.irf_table(fit).responses[0].steps)
```

**输出**

```text
None
```

### `IvSvarResults`

**Stata 指令:** `ivsvar (what it reports)`

一次 `ivsvar` 拟合。它持有底层 `VARResults`——`fcast` 所需的一切都在那里，Stata 也是这样组织的——外加结构 `impact` 系数（Stata 的 1×neqs `e(b)`）。`stderr_impact` 为 `None`：Stata 从编译的 `gmm` 机制导出那些标准误，而报告一个编造的数字比不报更糟。

**签名**

```python
ws.IvSvarResults(target: 'str', instruments: 'list[str]', var_results: 'Any', impact: 'np.ndarray', stderr_impact: 'np.ndarray | None' = None, scale: 'float' = 1.0, estimator: 'str' = 'gmm', notes: 'list[str]' = <factory>) -> None
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 150
y1 = np.zeros(n)
y2 = np.zeros(n)
proxy = np.zeros(n)
for t in range(1, n):
    shock = rng.normal()
    y1[t] = 0.6 * y1[t - 1] + 0.3 * shock + rng.normal(scale=0.5)
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + 0.5 * shock + rng.normal(scale=0.5)
    proxy[t] = shock + rng.normal(scale=0.2)
frame = pd.DataFrame({'y1': y1, 'y2': y2, 'proxy': proxy})
outcome = ws.ivsvar(frame, 'y1', 'proxy', ['y1', 'y2'], lags=1)
print(outcome.stderr_impact, list(outcome.to_dict()))
```

**输出**

```text
None
```

### `JohansenResults`

**Stata 指令:** `vecrank / vec johansen`

Johansen 协整结果：`select_rank()` 按指定统计量选秩，`to_frame()` 给出迹统计量与最大特征值表，`to_stata_table()` 渲染 Stata `vec_rank` 打印的块。

**签名**

```python
ws.JohansenResults(trace: 'np.ndarray', trace_critical: 'np.ndarray', maxeig: 'np.ndarray', maxeig_critical: 'np.ndarray', eigenvectors: 'np.ndarray', diagnostics: 'Any' = None, context: 'Any' = None) -> None
```

**示例**

```python
r = ws.VECM(base[['y', 'x1']].to_numpy(), coint_rank=1, lags=1).johansen()
print(r.to_frame().head(3))
```

**输出**

```text
None
```

### `KpssResults`

**Stata 指令:** `kpss`

`kpss` 返回的对象：每个被检验的滞后一行（`to_frame()`），每行含 KPSS 统计量与所请求 `trend` 情形下的临界值。

**签名**

```python
ws.KpssResults(rows: 'tuple[KpssRow, ...]', trend: 'bool', nobs: 'int', critical: 'dict[float, float]', name: 'str' = '', maxlag_explicit: 'bool' = False) -> None
```

**示例**

```python
r = ws.kpss(base.y.to_numpy())
print(r.to_frame().head(3))
```

**输出**

```text
None
```

### `LfitResults`

**Stata 指令:** `estat gof, lfit`

Hosmer-Lemeshow 式拟合优度结果：`to_dict()` 给出 Pearson 卡方、p 值与分组数。它是 `estat_gof` 除 `GofResult` 之外可能返回的第二种对象。

**签名**

```python
ws.LfitResults(*, chi2: 'float', pvalue: 'float', df: 'float', patterns: 'int', depvar: 'str' = '', model_label: 'str' = 'logistic', n_obs: 'int' = 0) -> 'None'
```

**示例**

```python
fit = ws.Logit.from_formula('yb ~ x1', base).fit()
print(ws.estat_gof(fit, group=10).to_dict())
```

**输出**

```text
None
```

### `LinkTestResults`

**Stata 指令:** `linktest`

`ws.linktest` 返回的对象：连接检验的 hat 与 hatsq 系数（`_hat`、`_hatsq`）、其标准误，以及 `_hatsq` 的 p 值——用于发现连接函数误设的那一项。

**签名**

```python
ws.LinkTestResults(t_statistic: 'float', df: 'float', pvalue: 'float', hat_coefficient: 'float', hatsq_coefficient: 'float') -> None
```

**示例**

```python
r = ws.linktest(ws.Regress.from_formula('y ~ x1', base).fit())
print(round(r.pvalue, 6))
```

**输出**

```text
None
```

### `LmarResults`

**Stata 指令:** `varlmar / veclmar`

VAR/VECM 的拉格朗日乘子自相关结果：`to_frame()` 给出每个被检验滞后一行，含 LM 统计量与 p 值。

**签名**

```python
ws.LmarResults(rows: 'tuple[LmarRow, ...]') -> None
```

**示例**

```python
r = ws.var_lmar(ws.VAR(base[['y', 'x1']].to_numpy(), lags=1).fit(), mlag=1)
print(r.to_frame())
```

**输出**

```text
None
```

### `Lvr2Table`

**Stata 指令:** `lvr2plot (the returned table)`

杠杆值对残差平方（Stata `lvr2plot`）。两个轴都按各自的均值归一化——杠杆轴除以 `mean(h)`、残差轴除以 `mean(e^2)`——这使两条参考线正好落在 1 上。

**签名**

```python
ws.Lvr2Table(leverage: 'np.ndarray', squared_residual: 'np.ndarray', leverage_mean: 'float' = 0.0, residual_mean: 'float' = 0.0) -> None
```

**示例**

```python
from westata import Lvr2Table
import numpy as np
print(len(Lvr2Table(np.array([0.1, 0.2]), np.array([0.3, 0.4])).leverage))
```

**输出**

```text
None
```

### `MTEST_METHODS`

**Stata 指令:** `(the mtest() adjustments Stata offers)`

`estat hettest, mtest(...)` 接受的多重检验校正：bonferroni、holm、sidak、noadjust。

**示例**

```python
print(ws.MTEST_METHODS)
```

**输出**

```text
None
```

### `MTestResults`

**Stata 指令:** `estat hettest, mtest(...)`

多重检验校正后的异方差检验结果：逐变量 `to_dict()`、表格 `to_frame()`、原始 p 值矩阵 `to_matrix()`。`MTEST_METHODS` 列出 Stata 提供的校正方法。

**签名**

```python
ws.MTestResults(table: 'Any', method: 'str') -> 'None'
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r = ws.estat_heteroskedasticity_test(fit, mtest='bonferroni')
print(r.to_dict())
```

**输出**

```text
None
```

### `MarginsTable`

**Stata 指令:** `margins (table)`

当 `margins` 调用产生多行时返回的多行容器。它是 `list` 的子类，因此可以像 `MarginsResult` 列表一样迭代与索引；其 `__str__` 渲染 Stata 的单张表格（一个标题、一套横线、下方若干行）。只产生一行的调用则返回裸的 `MarginsResult`。

**签名**

```python
ws.MarginsTable(iterable=(), /)
```

**示例**

```python
print(ws.margins(ws.Regress.from_formula('y ~ x1 + x2', base).fit(), dydx=['x1','x2']))
```

**输出**

```text
None
```

### `MoranResults`

**Stata 指令:** `estat moran`

Moran 空间自相关检验结果：`to_dict()` 给出 Moran I 统计量、无自相关下的期望值、标准差与 p 值。

**签名**

```python
ws.MoranResults(statistic: 'float', df: 'float', pvalue: 'float', moran_i: 'float', expected_i: 'float', z: 'float', errorlags: 'int' = 1) -> None
```

**示例**

```python
print('MoranResult is returned by estat_moran; see its entry for a runnable example')
```

**输出**

```text
None
```

### `MultinomialLogit`

**Stata 指令:** `mlogit depvar indepvars, base(#)`

多项 logit 回归。Stata 为每个结果类别存一组系数，**基准类别**那组为零但仍打印；statsmodels 只估计 `levels - 1` 组，所以这里把基准行**插入**而不是丢弃——丢弃会让后续每个系数整体错位一组，而结果看起来仍然合理。二值结果会被拒绝并提示改用 `Logit`。

**签名**

```python
ws.MultinomialLogit(endog: 'Any', exog: 'Any', *, param_names: 'list[str] | None' = None, freq_weights: 'Any' = None) -> 'None'
```

**`MultinomialLogit.from_formula`**

```python
MultinomialLogit.from_formula(formula: 'str', data: 'pd.DataFrame', *, subset: 'Any' = None, freq_weights: 'str | None' = None, weight_type: 'str | None' = None, pweight: 'str | None' = None, exposure: 'Any' = None, offset: 'Any' = None, baseoutcome: 'Any' = None) -> "'_DiscreteT'"
```

**`MultinomialLogit.fit`**

```python
MultinomialLogit.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Any' = None, *, maxiter: 'int' = 200, strict: 'bool' = False, constraints: 'Any' = None, eform: 'bool' = False, baseoutcome: 'float | None' = None, level: 'float | None' = None) -> 'Any'
```

**示例**

```python
lv = (base['ycnt'] > base['ycnt'].median()).astype(int) + (base['ycnt'] > base['ycnt'].quantile(0.75)).astype(int)
f = ws.MultinomialLogit(lv.to_numpy(), np.column_stack([base['x1'], base['x2'], np.ones(len(base))]), param_names=['x1','x2','_cons']).fit()
np.round(f.e['ll'], 4)
```

**输出**

```text
-181.4397
```

### `MundlakResults`

**Stata 指令:** `estat mundlak`

Mundlak 设定检验结果：被检验的项、`chibar2` 统计量、其自由度与 `pvalue`。拒绝意味着随机效应估计量不一致。

**签名**

```python
ws.MundlakResults(statistic: 'float', df: 'float', pvalue: 'float', tested: 'list[str]') -> None
```

**示例**

```python
print('MundlakResult is returned by estat_mundlak; see its entry for a runnable example')
```

**输出**

```text
None
```

### `Newey`

**Stata 指令:** `newey depvar indepvars, lag(#) [noconstant] [aw=...]`

`ws.newey_west` 的类形式（R2.7）：OLS 拟合，VCE 为 Newey-West HAC 求和。`lag` 是**模型**的必填选项，属构造阶段而非 `fit()`。`fit()` **不接受 `cov_type`**——Stata 的 `newey_west` 没有 `vce()` 选项，HAC 方差就是估计量本身。标准参数顺序用 `Newey.from_formula(formula, data, lag=...)`；要与函数位置顺序一致则用 `Newey(data, formula, lag=...)`。`ws.Newey.from_formula(...).fit()` 保留为同一实现的薄包装。

**签名**

```python
ws.Newey(data: 'pd.DataFrame', formula: 'str', *, lag: 'int', time: 'Any' = None, force: 'bool' = False, noconstant: 'bool' = False, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`Newey.from_formula`**

```python
Newey.from_formula(formula: 'str', data: 'pd.DataFrame', *, lag: 'int', time: 'Any' = None, force: 'bool' = False, noconstant: 'bool' = False, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'Newey'"
```

**`Newey.fit`**

```python
Newey.fit(self, *, lag: 'int | None' = None, level: 'float | None' = None) -> 'NeweyWestResults'
```

**示例**

```python
r = ws.Newey.from_formula('y ~ x1', base, lag=2).fit()
print(r.cov_type, round(float(r.params.iloc[0]), 6))
```

**输出**

```text
None
```

### `NnmatchResults`

**Stata 指令:** `teffects nnmatch`

`treatment_effects_nnmatch` 返回的对象：ATE/ATET 的 `estimate`、标准误与 p 值、置信界，以及潜在结果均值。

**签名**

```python
ws.NnmatchResults(ate: 'float', nobs: 'int', treated: 'int', controls: 'int', nneighbor: 'int', matches_min: 'int', matches_max: 'int', metric: 'str' = 'mahalanobis', caliper: 'float' = inf, atet: 'float' = nan, estimand: 'str' = 'ate', se: 'float' = nan, z: 'float' = nan, pvalue: 'float' = nan, ci_lower: 'float' = nan, ci_upper: 'float' = nan) -> None
```

**示例**

```python
r = ws.treatment_effects_nnmatch(base.y.to_numpy(), base.yb.to_numpy(), base[['x1', 'x2']].to_numpy())
print(round(r.ate, 6))
```

**输出**

```text
None
```

### `OverlapTable`

**Stata 指令:** `teffects overlap`

`teoverlap` 背后的重叠表：两侧的倾向得分分布，即 `teffects overlap` 所画的内容。

**签名**

```python
ws.OverlapTable(control_level: 'float', treated_level: 'float', control: 'dict[str, float]', treated: 'dict[str, float]', values: 'np.ndarray', treatment: 'np.ndarray') -> None
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(1)
n = 300
z = rng.normal(size=n)
treatment = (rng.uniform(size=n) < 1 / (1 + np.exp(-z))).astype(float)
score = 1 / (1 + np.exp(-z))
print(type(ws.teoverlap(score, treatment, plot=False)).__name__)
```

**输出**

```text
None
```

### `PacTable`

**Stata 指令:** `pac (the returned table)`

Stata `pac` 背后的偏自相关表。与 `AcTable` 不同，它的置信带是**常数** `1/sqrt(n)`，因为第 k 阶偏自相关是条件估计的，不像普通自相关那样累积。

**签名**

```python
ws.PacTable(lags: 'np.ndarray', values: 'np.ndarray', lower: 'np.ndarray', upper: 'np.ndarray', level: 'float' = 0.95) -> None
```

**示例**

```python
import numpy as np, westata as ws
series = np.random.default_rng(3).normal(size=150)
table = ws.pac_table(series, lags=4)
print(len(table.values), round(float(table.values[0]), 4))
```

**输出**

```text
None
```

### `PanelDesResults`

**Stata 指令:** `xtdes`

`panel_describe` 的结果：实体/时间范围、`T_i` 分位数、`patterns`（观测模式）及其频数。

**签名**

```python
ws.PanelDesResults(entity: 'str', time: 'str', entities: 'int', periods: 'int', nobs: 'int', first_entity: 'Any' = None, second_entity: 'Any' = None, last_entity: 'Any' = None, first_time: 'Any' = None, second_time: 'Any' = None, last_time: 'Any' = None, delta: 'float | None' = None, span: 'int' = 0, size_quantiles: 'dict[str, float]' = <factory>, patterns: 'list[tuple[str, int]]' = <factory>) -> None
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
result = ws.panel_describe(panel, entity="pid", time="year")
print(result.patterns)
```

**输出**

```text
None
```

### `PanelOveridResults`

**Stata 指令:** `r(j), r(jdf), r(jp) after xtoverid`

`ws.panel_overid` 返回的对象。字段：`statistic`（`r(j)`）、`df`（`r(jdf)`，过度识别约束个数）、`pvalue`（`r(jp)`）、`tested`（被约束为零的系数名）、`description`（所比较的假设——`xtreg, re` 情形下为 "fixed vs random effects"）以及 `model`（被重新估计的估计量）。`str()` 复现 Stata 打印的三行；`to_dict()` 给出三个 `r()` 名字，`to_frame()` 给出单行 DataFrame。

**签名**

```python
ws.PanelOveridResults(statistic: 'float', df: 'float', pvalue: 'float', tested: 'list[str]', description: 'str' = 'fixed vs random effects', model: 'str' = 'xtreg re') -> None
```

**示例**

```python
fit = ws.PanelRegressRE.from_formula("y ~ x1", base, entity="firm", time="year").fit()
r = ws.panel_overid(fit)
print(r.statistic, r.df, r.pvalue)
```

**输出**

```text
None
```

### `PanelRegressMLE`

**Stata 指令:** `xtreg ypanel x1 x2, mle`

用**极大似然**估计的随机效应回归（Stata `xtreg, mle`）。`PanelRegressRE` 是代入 Swamy-Arora 方差成分的 GLS `xtreg, re`，而本类在同一随机效应似然中对系数与两个方差成分**同时**求极大，因此 `sigma_u` 会明显不同。底层用 statsmodels 的 `MixedLM` 以 ML（非 REML）配合 Powell 优化器拟合；标准误来自观测信息阵之逆。返回 `StataResults`；稳健或聚类 VCE 会被拒绝，因为 Stata 的 `mle` 也不接受它们。 `e()` 里带 Stata 自己的似然标量：`e(ll)` 与 `e(ll_0)`（表头 LR chi2 用的常数项模型）、`e(ll_c)`（**混合** OLS 拟合）以及 `e(chi2_c) = 2*(e(ll) - e(ll_c))`，也就是方差成分下方那行 `LR test of sigma_u=0`；`e(g_min)`/`e(g_avg)`/`e(g_max)` 给出 `Obs per group`。`lin_1992.dta` 实测（对照 StataNow 19.5）：`ll_c = 100.785038`、`chi2_c = 464.224713`、`g_min = g_avg = g_max = 17`。 三个方差成分行都带标准误，两个 sigma 还带置信区间，与 Stata 一致。这些标准误无法从 statsmodels 取得——它的协方差只覆盖固定效应加上随机效应方差的一个内部变换，而残差尺度 是被 profile 掉的——因此这里从模型自身的似然构造信息阵。该似然在求导之前已与 statsmodels 的 `llf` 校验到 2.8e-13；由于 Powell 在 `sigma_u` 上比 Stata 早停约 4e-06（而似然本身只差 5.7e-09），这里又本地重优化了一次。`e(sigma_u_se)`、`e(sigma_e_se)`、`e(rho_se)` 存标准误，`e(sigma_u_ci)`/`e(sigma_e_ci)` 存对数尺度的区间界限；对照 StataNow 19.5 在 lin_1992.dta 上实测，七位小数一致。`rho` 的区间**刻意不复现**：它打印的界限意味着上下两侧乘数不等，而 log、logit、atanh、Fieller 都无法复现，故省略而不猜测。 信息阵在**方差尺度**（sigma_u^2、sigma_e^2）上构造，这与 Baltagi 对随机效应模型的处理以及 Stata 的 `vce(oim)` 一致。若改成在对数尺度上对集中似然求导，var(sigma_e) 与 Stata 的 `e(V)` 会差 1.3e-05 且换任何步长都修不好；换回方差尺度后同样的导数落在 2e-06 以内，表中两行 `/sigma_` 与 Stata **逐字符相同**，含置信区间端点。 `rho` 的标准误是唯一在打印末位仍有差异的量（.0486811 对 .0486812，相差 8.8e-08，舍入边界在 .04868115）：在 4e-5 到 3e-6 之间扫描步长，没有任何取值能同时满足三项的打印结果，故如实记作数值微分残差而不去凑。 方差成分在构造信息阵之前，会在同一似然上用 Newton 步精修。这一点比听起来重要：置信区间是 `exp(log(s) -/+ z se/s)`，sigma 的第九位小数会带动区间端点的第七位。仅用 Nelder-Mead 会停在约 1e-09 之外，此时只有极窄的 Hessian 步长能打印一致；精修之后，1.32e-05 到 1.5e-05 的每个步长都能复现 Stata 的两行。

**签名**

```python
ws.PanelRegressMLE(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressMLE.from_formula`**

```python
PanelRegressMLE.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str', subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressFE'"
```

**`PanelRegressMLE.fit`**

```python
PanelRegressMLE.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, ssc: 'SSC | None' = None, *, entity_effects: 'bool' = False, time_effects: 'bool' = False, level: 'float | None' = None) -> 'StataResults'
```

**示例**

```python
ws.PanelRegressMLE.from_formula('ypanel ~ x1 + x2', base, entity='firm', time='year').fit().summary(style='stata')
```

**输出**

```text

Random-effects ML regression                         Number of obs    =    200
Group variable: firm                                 Number of groups =     40

Random effects u_i ~ Gaussian                        Obs per group:
                                                                  min =      5
                                                                  avg =    5.0
                                                                  max =      5

                                                     LR chi2(2)       =  82.25
Log likelihood = -308.62872                          Prob > chi2      = 0.0000

------------------------------------------------------------------------------
      ypanel | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
          x1 |   .7282049    .072845    10.00   0.000     .5854313    .8709784
          x2 |  -.1199841   .0780419    -1.54   0.124    -.2729434    .0329752
       _cons |   .8439937   .1404197     6.01   0.000     .5687762    1.119211
------------------------------------------------------------------------------
-------------+----------------------------------------------------------------
    /sigma_u |   .7702664   .1153560                      .5743333   1.0330419
    /sigma_e |   .9841418   .0550432                      .8819620   1.0981597
         rho |   .3798778   .0783185                      .2391650    .5387907
------------------------------------------------------------------------------
LR test of sigma_u=0: chibar2(01) = 39.08             Prob >= chibar2 = 0.0000
```

### `PanelRegressPA`

**Stata 指令:** `xtreg, pa`

总体平均线性模型（Stata `xtreg, pa`），它**就是** `xtgee y x, family(gaussian) link(identity) corr(exchangeable)`。实测（StataNow 19.5，40×8 面板）两者逐位一致：`xtreg y x, pa` 给出 `x` 为 `.5596229`、标准误 `.0625491`，本包相同。

**签名**

```python
ws.PanelRegressPA(endog: 'Any', exog: 'Any', groups: 'Any', *, param_names: 'Sequence[str]', method: 'str', model_data: 'pd.DataFrame | None' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> 'None'
```

**`PanelRegressPA.from_formula`**

```python
PanelRegressPA.from_formula(formula: 'str', data: 'pd.DataFrame', *, entity: 'str', time: 'str | None' = None, subset: 'Any' = None, weights: 'Any' = None, weight_type: 'str | None' = None) -> "'PanelRegressPA'"
```

**`PanelRegressPA.fit`**

```python
PanelRegressPA.fit(self, cov_type: 'str | None' = None, cov_kwds: 'Mapping[str, Any] | None' = None, *, maxiter: 'int' = 500, strict: 'bool' = False, level: 'float | None' = None, eform: 'bool' = False, corr: 'str' = 'exchangeable') -> 'StataResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
rows = []
for unit in range(1, 41):
    effect = rng.normal()
    for period in range(1, 9):
        x = rng.normal()
        rows.append((unit, period, 1.0 + 0.5 * x + effect + rng.normal(), x))
frame = pd.DataFrame(rows, columns=['id', 't', 'y', 'x'])
fitted = ws.PanelRegressPA.from_formula('y ~ x', frame, entity='id').fit()
print(round(float(fitted.params['x']), 4))
```

**输出**

```text
None
```

### `PanelSerialResults`

**Stata 指令:** `xtserial`

Wooldridge 面板序列相关检验的结果。五个 `r()` 标量为：`corr`（差分残差的滞后系数，原假设下约为 -0.5）、`f` 与 `df`/`df_r`（“该系数等于 -0.5”的 Wald 检验）以及 `p`。另有 `nobs`（Stata 打印的第一阶段样本量）、`n_panels`，以及 `first_stage`——差分回归本身，类型为 `StataResults`——和 `first_stage_table()`（其渲染后的表格）。`str()` 复现 Stata 的三行检验块。

**签名**

```python
ws.PanelSerialResults(corr: 'float', f: 'float', df: 'int', df_r: 'int', p: 'float', nobs: 'int', n_panels: 'int', first_stage: 'Any' = None) -> None
```

**示例**

```python
d = base.assign(pid=(np.arange(len(base)) % 12) + 1, period=(np.arange(len(base)) // 12) + 1)
r = ws.panel_serial(d, 'y ~ x1 + x2', entity='pid', time='period')
print(round(r.f, 6), r.df_r)
```

**输出**

```text
None
```

### `PanelSetResults`

**Stata 指令:** `xtset pid year`

`panel_set` 的结果：`balance`（平衡性标签）、时间范围、`delta` 及面板维度。

**签名**

```python
ws.PanelSetResults(entity: 'str', time: 'str', balance: 'str', first_time: 'Any' = None, last_time: 'Any' = None, delta: 'float | None' = None, gapped: 'bool' = False, entities: 'int' = 0, periods: 'int' = 0, nobs: 'int' = 0) -> None
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
result = ws.panel_set(panel, entity="pid", time="year")
print(result.balance)
```

**输出**

```text
None
```

### `PanelSumResults`

**Stata 指令:** `xtsum y k1`

`panel_summarize` 的结果：`variables` 中每个变量一项，含 `overall` / `between` / `within` 的均值、标准差、最小值与最大值。

**签名**

```python
ws.PanelSumResults(entity: 'str', time: 'str', variables: 'list[tuple[str, dict[str, float], dict[str, float], dict[str, float]]]' = <factory>, nobs: 'int' = 0, entities: 'int' = 0, periods: 'int' = 0) -> None
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
result = ws.panel_summarize(panel, ["y"], entity="pid", time="year")
print(result.variables[0][3]["sd"])
```

**输出**

```text
None
```

### `PanelTest0Results`

**Stata 指令:** `xttest0`

随机效应的 Breusch-Pagan LM 检验：`chibar2`、其 p 值，以及方差成分 `var_u`、`var_e`、`var_y`。

**签名**

```python
ws.PanelTest0Results(chibar2: 'float', pvalue: 'float', var_u: 'float', var_e: 'float', var_y: 'float', nobs: 'int', entities: 'int', periods: 'int', depvar: 'str' = '', entity_name: 'str' = '', time_name: 'str' = '') -> None
```

**示例**

```python
fit = ws.PanelRegressRE.from_formula('y ~ x1', base, entity='firm', time='year').fit()
r = ws.panel_test0(fit)
print(round(r.chibar2, 6))
```

**输出**

```text
None
```

### `PanelUnitRootResults`

**Stata 指令:** `xtunitroot ips/llc`

`XtUnitroot(...).fit()` 返回的对象：承载 p 值的统计量（`name` 说明是哪个，IPS 为 'Z-t-tilde-bar'）、p 值，以及 `details` 中的逐面板明细块。

**签名**

```python
ws.PanelUnitRootResults(statistic: 'float', pvalue: 'float', test: 'str', name: 'str' = '', details: 'Mapping[str, float] | None' = None) -> None
```

**示例**

```python
r = ws.PanelUnitroot.from_formula('y ~ 1', base, entity='firm', time='year').fit()
print(r.name, round(r.pvalue, 6))
```

**输出**

```text
None
```

### `PlaceboResults`

**Stata 指令:** `rcm ..., placebo(...) (the returned tables)`

`rcm ..., placebo(...)` 得到的空间/时间稳健性表。两个检验都用**假的**处理指派重跑**整个**流程，再看真实的那一个是否突出：空间安慰剂替换**处理单元**，时间安慰剂在真实单元上替换**处理期**。实测（StataNow 19.5）两者打印的表头不同，故它们保存为两个独立的元组而不是一张表。

**签名**

```python
ws.PlaceboResults(in_space: 'tuple[PlaceboRow, ...]' = (), in_time: 'tuple[PlaceboRow, ...]' = ()) -> None
```

**示例**

```python
from westata import PlaceboResults, PlaceboRow
row = PlaceboRow('unit 1', 1.0, 2.0, 2.0)
result = PlaceboResults(in_space=(row,))
print(len(result.in_space), len(result.in_time))
```

**输出**

```text
None
```

### `PlaceboRow`

**Stata 指令:** `rcm ..., placebo(...) (one row)`

Stata 安慰剂表中的一行——真实单元，或一个假单元/假时间。实测（StataNow 19.5），空间安慰剂表每行打印四列：`Unit`、`Pre MSPE`、`Post MSPE`，以及相对处理单元自身 pre-MSPE 的比值 `Post/Pre MSPE`。

**签名**

```python
ws.PlaceboRow(label: 'Any', pre_mspe: 'float', post_mspe: 'float', relative_pre: 'float') -> None
```

**示例**

```python
from westata import PlaceboRow
row = PlaceboRow('fake unit 2', 1.5, 3.0, 2.0)
print(row.label, row.relative_pre)
```

**输出**

```text
None
```

### `PortmanteauResults`

**Stata 指令:** `wntestq`

混成（Ljung-Box / Box-Pierce）检验结果：所采用滞后阶下的 `q` 统计量、`df` 自由度与 `pvalue`。

**签名**

```python
ws.PortmanteauResults(q: 'float', df: 'int', pvalue: 'float', lags: 'int', n_gaps: 'int' = 0) -> None
```

**示例**

```python
r = ws.wntestq(ws.Regress.from_formula('y ~ x1', base).fit(), lags=4)
print(round(r.q, 6))
```

**输出**

```text
None
```

### `Prais`

**Stata 指令:** `prais depvar indepvars [, corc]`

`ws.prais` 的类形式（R2.7）：Prais-Winsten / Cochrane-Orcutt AR(1) 估计量。`corc` 选择 Cochrane-Orcutt 变换（丢弃第一个观测而非按 sqrt(1-rho^2) 缩放），属**模型**选项，在构造阶段给出。`fit()` **不接受 `cov_type`**——Stata 的 `prais` 没有 `vce()` 选项。**注意顺序**：`Prais(data, formula)` 沿用函数的位置顺序，与本包其他 `from_formula` 相反；要标准顺序请用 `Prais.from_formula(formula, data)`。

**签名**

```python
ws.Prais(data: 'pd.DataFrame', formula: 'str', *, maxiter: 'int' = 100, tolerance: 'float' = 1e-06, corc: 'bool' = False) -> 'None'
```

**`Prais.from_formula`**

```python
Prais.from_formula(formula: 'str', data: 'pd.DataFrame', *, maxiter: 'int' = 100, tolerance: 'float' = 1e-06, corc: 'bool' = False) -> "'Prais'"
```

**`Prais.fit`**

```python
Prais.fit(self, *, level: 'float | None' = None) -> 'PraisResults'
```

**示例**

```python
r = ws.Prais.from_formula('y ~ x1', base).fit()
print(round(float(r.rho), 6), round(float(r.params.iloc[0]), 6))
```

**输出**

```text
None
```

### `PraisResults`

**Stata 指令:** `prais depvar indepvars`

Prais-Winsten AR(1) 估计的结果。除常规接口外，它还记录估计出的自相关系数 `rho`、迭代次数以及是否收敛，因为该估计量是迭代的，由 `maxiter`/`tolerance` 控制。

**签名**

```python
ws.PraisResults(**values: 'object') -> 'None'
```

**示例**

```python
r = ws.Prais.from_formula('y ~ x1', base).fit()
print(round(r.rho, 6))
```

**输出**

```text
None
```

### `PsmatchResults`

**Stata 指令:** `teffects psmatch`

`treatment_effects_psmatch` 返回的对象：由倾向得分匹配算出的 ATET 估计，含标准误、p 值与置信界。

**签名**

```python
ws.PsmatchResults(ate: 'float', nobs: 'int', treated: 'int', controls: 'int', nneighbor: 'int', matches_min: 'int', matches_max: 'int', outcome: 'str', caliper: 'float' = nan, atet: 'float' = nan, atc: 'float' = nan, estimand: 'str' = 'ate', treatment_model: 'str' = 'logit', se: 'float' = nan, z: 'float' = nan, pvalue: 'float' = nan, ci_lower: 'float' = nan, ci_upper: 'float' = nan, variance_matches_stata: 'bool' = True, level: 'float' = 0.95, noci: 'bool' = False, nopvalues: 'bool' = False, pstolerance: 'float' = 1e-05, osample: 'Any' = None, caliper_notice: 'str' = '', overlap_violations: 'Any' = None, matched_ids: 'Any' = None, treatment: 'Any' = None, covariates: 'Any' = None, covariate_names: 'Any' = None, propensity_score: 'Any' = None, robust_variance: 'float' = nan) -> None
```

**示例**

```python
r = ws.treatment_effects_psmatch(base.y.to_numpy(), base.yb.to_numpy(), base[['x1']].to_numpy())
print(round(r.ate, 6))
```

**输出**

```text
None
```

### `PwCompareTable`

**Stata 指令:** `pwcompare`

由 `LincomResult` 组成的列表，每个成对比较一行，并能渲染 Stata 的整张成对比较表。`to_frame()` 给出逐比较的行。

**签名**

```python
ws.PwCompareTable(rows: 'Sequence[LincomResults]', *, term: 'str' = '', margin_label: 'str' = 'asbalanced', comparison: 'str' = 'Unadjusted', level: 'float' = 0.95) -> 'None'
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + C(firm)', base.assign(firm=base.firm % 3)).fit()
r = ws.pairwise_compare(fit, 'firm')
print(len(r))
```

**输出**

```text
None
```

### `RDBWSelect`

**Stata 指令:** `rdbwselect y x, c(0)`

MSE 最优带宽选择，覆盖 Stata 接受的全部十个选择器：`mserd`、`msetwo`、`msesum`、`msecomb1`、`msecomb2`、`cerrd`、`certwo`、`cersum`、`cercomb1`、`cercomb2`。（`cctt`、`esrd`、`esum`、`esettwo`、`escomb1`、`escomb2` 在 Stata 里返回 rc=7，不是 `bwselect` 取值。）

`bwrestrict`（默认开启）把每个单侧带宽钳制到该侧的数据 range（ado 545/546、559/560、571/572），把每个池化带宽钳制到 `bw_max = max(range_l, range_r)`（ado 511/512、580/587/593/599）。

带宽现已精确到机器精度：三份数据 × 三个多项式阶数，最差相对误差 2.9e-9%，18 个打印数字中 10 个优于 1e-11。

`masspoints(adjust)` 是 Stata 默认，现在也是 Python 默认。pilot 带宽用 `M`（运行变量的不同取值个数），不是 `N`。没有重复值时二者相等，所以三份连续验证数据都看不出差别。在 `rdrobust_senate.dta` 上 N=1390 而 M=1352：`N^(-1/5)` 给出 h=17.708（差 0.26%），`M^(-1/5)` 给出 17.754397296052，与 Stata 精确一致。

**签名**

```python
ws.RDBWSelect(response=None, running=None, *, data=None, cutoff: 'float' = 0.0, order: 'int' = 1, bias_order: 'int' = 0, deriv: 'int' = 0, kernel: 'str' = 'triangular', bwselect: 'str' = 'mserd', scaleregul: 'float' = 1.0, matches: 'int' = 3, stdvars: 'bool' = True, covs=None, fuzzy=None, weights=None, all_selectors: 'bool' = False) -> 'None'
```

**`RDBWSelect.from_formula`**

```python
RDBWSelect.from_formula(formula: 'str', data, **options) -> "'RDBWSelect'"
```

**`RDBWSelect.fit`**

```python
RDBWSelect.fit(self, *, level: 'float | None' = None) -> 'RDBWSelectResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(3)
x = rng.uniform(-1, 1, size=800)
y = 0.8 * (x > 0) + 0.3 * x + rng.normal(scale=0.3, size=800)
result = ws.rdbwselect(y, x, cutoff=0.0, order=1, bwselect='mserd')
print(round(result.h['mserd'][0], 4), round(result.b['mserd'][0], 4))
```

**输出**

```text
None
```

### `RDBWSelectResults`

**Stata 指令:** `rdbwselect y x, c(0) (what it returns)`

`h` 与 `b` 都是以选择器为键的字典，每个值是 `(左, 右)` 对，因此一次调用即可拿到全部十个选择器。`bandwidth` 与 `bias_bandwidth` 给出所请求选择器的那一对。

**签名**

```python
ws.RDBWSelectResults(*, selector: 'str', h: 'dict[str, tuple[float, float]]', b: 'dict[str, tuple[float, float]]', cutoff: 'float', nobs: 'int', nobs_left: 'int', nobs_right: 'int', order: 'int', bias_order: 'int', kernel: 'str', fuzzy: 'bool', covariate_adjusted: 'bool') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(3)
x = rng.uniform(-1, 1, size=800)
y = 0.8 * (x > 0) + 0.3 * x + rng.normal(scale=0.3, size=800)
result = ws.rdbwselect(y, x, all_selectors=True)
print(sorted(result.h))
```

**输出**

```text
None
```

### `RDDensity`

**Stata 指令:** `rddensity x, c(0)`

对运行变量做操纵检验。`pvalue` 检验密度在断点处连续的原假设；`theta_left`/`theta_right` 是两侧的密度水平估计。

**签名**

```python
ws.RDDensity(running=None, *, data=None, running_name='', **options) -> 'None'
```

**`RDDensity.from_formula`**

```python
RDDensity.from_formula(formula: 'str', data, **options) -> "'RDDensity'"
```

**`RDDensity.fit`**

```python
RDDensity.fit(self, *, level: 'float | None' = None)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(5)
x = rng.uniform(-1, 1, size=1000)
result = ws.rddensity(x, cutoff=0.0)
print(round(result.pvalue, 4))
```

**输出**

```text
None
```

### `RDDensityResults`

**Stata 指令:** `rddensity x, c(0) (what it returns)`

两侧的密度水平 `theta_left` 与 `theta_right`、操纵检验统计量与 `pvalue`，以及所用的带宽。

**签名**

```python
ws.RDDensityResults(*, cutoff: 'float', nobs: 'int', nobs_left: 'int', nobs_right: 'int', bandwidth_left: 'float', bandwidth_right: 'float', order: 'int', fitselect: 'str', kernel: 'str', estimates: 'dict', test_order: 'int | None' = None, estimates_p: 'dict | None' = None, plot_data: 'dict | None' = None, running_name: 'str' = '', nobs_effective_left: 'int | None' = None, nobs_effective_right: 'int | None' = None, bw_method: 'str' = '', vce: 'str' = 'jackknife', masspoints_adjusted: 'bool' = False, binomial: 'list | None' = None, binom_prob: 'float' = 0.5, level: 'float' = 0.95, show_all: 'bool' = False) -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(5)
x = rng.uniform(-1, 1, size=1000)
result = ws.rddensity(x, cutoff=0.0)
print(round(result.pvalue, 4))
```

**输出**

```text
None
```

### `RDFuzzy`

**Stata 指令:** `rdrobust ..., fuzzy() (the class form)`

`rd_fuzzy` 的类形式，使模糊断点回归与其他 RD 入口一样提供 `from_variables(...).fit()`，而不是本族里唯一只能以函数调用的命令。

**签名**

```python
ws.RDFuzzy(response: 'Any', running: 'Any', treatment: 'Any', *, cutoff: 'float' = 0.0, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None, order: 'int' = 1, bias_order: 'int' = 0, kernel: 'str' = 'triangular', covs: 'Any' = None, weights: 'Any' = None, level: 'float' = 0.95) -> 'None'
```

**`RDFuzzy.fit`**

```python
RDFuzzy.fit(self, *, level: 'float | None' = None) -> 'RDFuzzyResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4402)
n = 300
running = rng.uniform(-1, 1, size=n)
treatment = (running > 0) * 0.85 + rng.uniform(0, 0.3, size=n)
y = 0.6 * (treatment > 0.5) + rng.normal(scale=0.3, size=n)
frame = pd.DataFrame({'y': y, 'run': running, 'treat': treatment})
print(round(float(ws.RDFuzzy.from_variables('y', 'run', 'treat', frame, cutoff=0.0).fit().tau), 4))
```

**输出**

```text
None
```

### `RDFuzzyResults`

**Stata 指令:** `rdrobust ..., fuzzy() (what it reports)`

一次模糊断点回归的结果：Wald 比值 `tau`，以及构造它的两次锐断点拟合 `first_stage` 与 `reduced_form`——这样读者能看出比值的变化来自分子还是分母。

**签名**

```python
ws.RDFuzzyResults(tau: 'float', se: 'float', ci_lower: 'float', ci_upper: 'float', pvalue: 'float', first_stage: 'float', first_stage_se: 'float', reduced_form: 'float', reduced_form_se: 'float', bandwidth: 'float', nobs: 'int', nobs_effective_left: 'int', nobs_effective_right: 'int', cutoff: 'float', level: 'float', kernel: 'str', covariance_treated_as_zero: 'bool' = True) -> None
```

**示例**

```python
import inspect
from westata import RdFuzzyResults
sig = inspect.signature(RdFuzzyResults.__init__)
print(len(sig.parameters) - 1)
```

**输出**

```text
None
```

### `RDMC`

**Stata 指令:** `rdmc y x, cvar(cvar)`

Cattaneo、Titiunik、Vazquez-Bare 的多断点估计量，分合并效应、逐断点效应与平均效应三种假设。默认报告 `tau_bc`；`conventional=True` 时改看 `tau`。

**签名**

```python
ws.RDMC(response=None, running=None, cutoff_variable=None, *, data=None, order: 'int' = 1, kernel: 'str' = 'triangular', level: 'float' = 0.95, conventional: 'bool' = False, bandwidth: 'float | list[float] | None' = None, bias_bandwidth: 'float | list[float] | None' = None) -> 'None'
```

**`RDMC.from_formula`**

```python
RDMC.from_formula(formula: 'str', data, cutoff: 'str', **options)
```

**`RDMC.fit`**

```python
RDMC.fit(self, *, level: 'float | None' = None)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(9)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 0.7 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdmc(y, x, cv)
print(round(float(result.tau_bc), 4) if hasattr(result, 'tau_bc') else 'ok')
```

**输出**

```text
None
```

### `RDMCPlot`

**Stata 指令:** `rdmcplot y x, cvar(cvar)`

多断点设计下每个 cutoff 的分箱绘图数据，建立在 `RDPlot` 之上。图同样会画出来：一张合并图，每个 cutoff 一种颜色。每个 cutoff 贡献箱均值散点、两侧拟合线、断点虚线（`rdmcplot.ado` 481-495）。

层次开关就是 ado 第 17 行那一组，按 578-586 生效：`nobins`/`noscatter` 去掉散点，`nopoly` 去掉拟合线，`noxline` 去掉竖线，`nodraw`/`hide`/`plot=False` 完全不画。`ci=` 与 `shade=` 转给每个 per-cutoff 的 `rdplot`（ado 506）。`noscatter` 与 `nopoly` 同时给会抛 ValueError（ado 332-333）。

**签名**

```python
ws.RDMCPlot(response=None, running=None, cutoff_variable=None, *, data=None, order: 'int' = 1, binselect: 'str' = 'esmv', bins=None) -> 'None'
```

**`RDMCPlot.from_formula`**

```python
RDMCPlot.from_formula(formula: 'str', data, cutoff: 'str', **options)
```

**`RDMCPlot.fit`**

```python
RDMCPlot.fit(self, *, level: 'float | None' = None)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(7)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 1.0 + 2.0 * (x - cv) + rng.normal(0, 0.3, size=600)
result = ws.rdmcplot(y, x, cv, order=2, plot=False)
print([round(c, 2) for c in result.cutoffs])
```

**输出**

```text
None
```

### `RDMCPlotResults`

**Stata 指令:** `rdmcplot y x, cvar(cvar) (what it returns)`

每个 cutoff 一个 `RDPlotResults`，再加上决定画哪些层的开关。`figure` 与 `axis` 保存合并后的图。

**签名**

```python
ws.RDMCPlotResults(*, cutoffs: 'list[float]', plots: 'list', order: 'int', binselect: 'str', ci: 'float | None' = None, shade: 'bool' = False, nobins: 'bool' = False, nopoly: 'bool' = False, noxline: 'bool' = False) -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(7)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 1.0 + 2.0 * (x - cv) + rng.normal(0, 0.3, size=600)
result = ws.rdmcplot(y, x, cv, order=2, plot=False)
print(len(result.plots), [round(c, 2) for c in result.cutoffs])
```

**输出**

```text
None
```

### `RDMCResults`

**Stata 指令:** `rdmc y x, cvar(cvar) (what it returns)`

合并、逐断点与平均三种多断点估计 `tau` 及其标准误 `se`。

**签名**

```python
ws.RDMCResults(*, cutoffs: 'list[float]', estimates: 'list[float]', standard_errors: 'list[float]', bandwidths_left: 'list[float]', bandwidths_right: 'list[float]', nobs: 'list[int]', pooled_estimate: 'float', pooled_standard_error: 'float', weighted_estimate: 'float', weighted_standard_error: 'float', weights: 'list[float]', level: 'float', order: 'int', kernel: 'str') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(9)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 0.7 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdmc(y, x, cv)
print(type(result).__name__)
```

**输出**

```text
None
```

### `RDMS`

**Stata 指令:** `rdms y x, cvar(cvar)`

把运行变量在所有断点上视为同一种设计（堆叠设计）时的多断点分析，与 `rdmc` 中每个断点各有运行变量的情形相对。

**签名**

```python
ws.RDMS(response=None, running=None, cutoff_variable=None, *, data=None, order: 'int' = 1, kernel: 'str' = 'triangular', conventional: 'bool' = False, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None) -> 'None'
```

**`RDMS.from_formula`**

```python
RDMS.from_formula(formula: 'str', data, cutoff: 'str', **options)
```

**`RDMS.fit`**

```python
RDMS.fit(self, *, level: 'float | None' = None)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(13)
x = rng.uniform(-1, 1, size=600)
cv = rng.choice([-0.3, 0.3], size=600)
y = 0.6 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdms(y, x, cv)
print(type(result).__name__)
```

**输出**

```text
None
```

### `RDMSResults`

**Stata 指令:** `rdms y x, cvar(cvar) (what it returns)`

堆叠设计下的多断点估计 `tau` 及其标准误 `se`。

**签名**

```python
ws.RDMSResults(*, estimate: 'float', standard_error: 'float', left_cutoff: 'float', right_cutoff: 'float', bandwidth: 'float', nobs: 'int', nobs_effective: 'int', order: 'int', kernel: 'str') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(13)
x = rng.uniform(-1, 1, size=600)
cv = rng.choice([-0.3, 0.3], size=600)
y = 0.6 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdms(y, x, cv)
print(type(result).__name__)
```

**输出**

```text
None
```

### `RDPlot`

**Stata 指令:** `rdplot y x, c(0)`

分箱后的 RD 绘图数据。八种 `binselect` 规则都能逐位复现 Stata 的分箱数。

**图是真的画出来的。** `rdplot(...)` 既返回分箱数据，也把图画出来并挂在 `result.figure` / `result.axis` 上。绘图选项与 Stata 一致（`rdplot.ado` 865-891）：`hide=True` 完全不画，`shade=True` 把区间画成填充带而不是误差棒，`plot=False` 是 `hide` 的 Python 写法。

**`ci(#)` 曾经是「接受但忽略」**：它只在签名里，函数体里一次都没读过。现按 Stata 定义实现（`rdplot.ado` 703 / 714-716）：`se = sd(箱内 y)/sqrt(箱内 N)`，乘数是 `-invt(N_bin-1, (1-ci/100)/2)` —— t 分位数、用该箱自己的自由度，不是正态分位数。

`str(result)` 打印 Stata 的汇总块，包括 `rdplot.ado` 727-784 / 848-858 的分箱诊断：IMSE 最优箱数、mimicking-variance 箱数、隐含 scale 与两个 WIMSE 权重。在 `rdrobust_senate.dta` 上是 8/15 与 9/35、scale 1.875/3.889，与 Stata 一致。「Bins selected」统计的是 Stata **建立**的箱数（包括可能的空箱），`genvars()` 只导出非空箱。

**签名**

```python
ws.RDPlot(response=None, running=None, *, data=None, outcome_name='', running_name='', **options) -> 'None'
```

**`RDPlot.from_formula`**

```python
RDPlot.from_formula(formula: 'str', data, **options)
```

**`RDPlot.fit`**

```python
RDPlot.fit(self, *, level: 'float | None' = None)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(11)
x = rng.uniform(-1, 1, size=400)
y = 0.9 * (x > 0) + 0.4 * x + rng.normal(scale=0.25, size=400)
result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, plot=False)
print(result.bins_left, result.bins_right)
```

**输出**

```text
None
```

### `RDPlotResults`

**Stata 指令:** `rdplot y x, c(0) (what it returns)`

分箱布局以及绘图所用的各层数据：每侧的分箱中心、箱内均值与观测数、多项式拟合；给了 `ci(#)` 时还有每箱一个 `(下界, 上界)`。`figure` 与 `axis` 保存画出的图，`hide=True` 时为 `None`。

**签名**

```python
ws.RDPlotResults(*, bins_left: 'int', bins_right: 'int', centers_left: 'np.ndarray', means_left: 'np.ndarray', counts_left: 'np.ndarray', centers_right: 'np.ndarray', means_right: 'np.ndarray', counts_right: 'np.ndarray', cutoff: 'float', binselect: 'str', order: 'int', nobs: 'int', fit_left: 'tuple[np.ndarray, np.ndarray] | None' = None, fit_right: 'tuple[np.ndarray, np.ndarray] | None' = None, ci_left: 'np.ndarray | None' = None, ci_right: 'np.ndarray | None' = None, ci_level: 'float' = 0.0, diagnostics_left: 'dict | None' = None, diagnostics_right: 'dict | None' = None, support_left: 'tuple[float, float] | None' = None, support_right: 'tuple[float, float] | None' = None, nobs_left: 'int' = 0, nobs_right: 'int' = 0, outcome_name: 'str' = '', running_name: 'str' = '', scale_left: 'float' = 1.0, scale_right: 'float' = 1.0) -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(11)
x = rng.uniform(-1, 1, size=400)
y = 0.9 * (x > 0) + 0.4 * x + rng.normal(scale=0.25, size=400)
result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, plot=False)
print(len(result.means_left), len(result.means_right), result.ci_level)
```

**输出**

```text
None
```

### `RDRBoundsResults`

**Stata 指令:** `rdrbounds x, wlist(0.1 0.2) gammalist(0.5 1 1.5)`

局部随机化断点回归的 Rosenbaum 界。`window=` 接受列表，对应 Stata 的 `wlist(numlist)`；结果按 gamma 主序排列，因为 Stata 的 `r(lbound)`/`r(ubound)` 是 `gammas x windows`。

**签名**

```python
ws.RDRBoundsResults(*, window: 'float | list[float]', gammas: 'list[float]', pvalues_lower: 'list[float]', pvalues_upper: 'list[float]', cutoff: 'float', reps: 'int', statistic: 'str', nulltau: 'float', fmpvalues_lower: 'list[float] | None' = None, fmpvalues_upper: 'list[float] | None' = None) -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(4)
y = np.concatenate([rng.normal(0, 1, 200), rng.normal(0.5, 1, 200)])
x = np.concatenate([rng.uniform(-1, 0, 200), rng.uniform(0, 1, 200)])
result = ws.rdrbounds(y, x, window=[0.5, 0.8], gammas=[1.0, 1.5], reps=50)
print(result.windows)
```

**输出**

```text
None
```

### `RDRandInfResults`

**Stata 指令:** `rdrandinf y x, wl(-0.5) wr(0.5)`

随机化推断的 `pvalue`，以及计算所用的窗口 `window`。

**签名**

```python
ws.RDRandInfResults(*, cutoff: 'float', window_left: 'float', window_right: 'float', statistic_name: 'str', observed_statistic: 'float', randomization_pvalue: 'float | None', permutation_interval: 'tuple[float, float] | None' = None, asymptotic_pvalue: 'float | None', asymptotic_se: 'float | None', nobs: 'int', nobs_left: 'int', nobs_right: 'int', reps: 'int', kernel: 'str', order: 'int', nulltau: 'float', assignment: 'str') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(6)
x = rng.uniform(-1, 1, size=300)
y = 0.8 * (x > 0) + rng.normal(scale=0.4, size=300)
result = ws.rdrandinf(y, x, window=(-0.5, 0.5), reps=100, seed=1)
print(type(result).__name__)
```

**输出**

```text
None
```

### `RDRobust`

**Stata 指令:** `rdrobust depvar running`

局部多项式断点回归估计：`tau` 是 `cutoff` 处的偏差校正跳跃，`se` 为其稳健标准误，另含两侧有效样本量。可显式给 `bandwidth`（MSE 最优带宽未实现，会明确报错）。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.RDRobust(response: 'Any', running: 'Any', *, cutoff: 'float' = 0.0, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None, order: 'int' = 1, bias_order: 'int' = 0, kernel: 'str' = 'triangular', covs: 'Any' = None, weights: 'Any' = None, vce: 'str' = 'nn', nnmatch: 'int' = 3, deriv: 'int' = 0, scalepar: 'float' = 1.0, rho: 'float | None' = None, bwselect: 'str | None' = None, outcome_name: 'str' = '', running_name: 'str' = '', all_output: 'bool' = False, detail_output: 'bool' = False) -> 'None'
```

**`RDRobust.fit`**

```python
RDRobust.fit(self, *, level: 'float | None' = None) -> 'RDRobustResults'
```

**示例**

```python
r = ws.RDRobust.from_variables('y', 'x1', base, bandwidth=0.5).fit()
print(round(float(r.tau), 6))
```

**输出**

```text
None
```

### `RDRobustResults`

**Stata 指令:** `rdrobust y x, c(0) (what it returns)`

Stata 从一次拟合报告三个估计，这三个都在这里。`tau` 是 `e(tau_cl)`，标准误为 `se`；`tau_bc` 是 `e(tau_bc)`；Robust 列则是 `tau_bc` 配它自己的 `se_tau_rb`，外加 `pv_rb`、`ci_l_rb`、`ci_r_rb`。

打印表有三种形态，对应 Stata 的选项：

| 模式 | 标题 | 行 | 区间列 |
|---|---|---|---|
| 默认 | `Sharp RD estimate` | Conventional、Robust | 带括号的单列 |
| `detail_output=True` | 复数句 | Conventional、Robust（Robust 的格子是横杠） | 拆两列 |
| `all_output=True` | 复数句 | Conventional、Bias-corrected、Robust | 拆两列 |

`Bias-corrected` 行只有 `all` 才有，且它复用**conventional 的标准误**（`rdrobust.ado` 1229）：点估计 `tau_bc`、标准误 `se_tau_cl`。若用 `se_tau_rb` 填这一行，打印出的 z 会是 Robust 行的数字。两种版式在 `rdrobust_senate.dta` 上都与 Stata 逐字符一致。

传 pandas Series（而不是 `.to_numpy()`）才能让 `Outcome:` 行显示真实变量名：`ws.RDRobust(df['vote'], df['margin'])` 输出 `Outcome: vote. Running variable: margin.`；传纯数组时保留通用的 `y`/`x`，因为名字确实不可知。

**三种核，全部与 Stata 精确一致。** `triangular`、`uniform`、`epanechnikov`，也接受 Stata 的缩写 `tri`、`uni`、`epa`。权重按 `rdrobust_kweight()`：

| 核 | `|u| <= 1` 上的权重 |
|---|---|
| triangular | `(1 - |u|)` |
| uniform | `0.5` |
| epanechnikov | `0.75 (1 - u²)` |

并且都要**除以 h**。这个 `/h` 与常数都是必需的：在 `tau` 里权重是**除数**会被约掉，但稳健偏差方差里的 `Q_q` 是 `R_p * W_h` 与 `W_b` 相乘，权重以**乘数**身份进入。把 uniform 留成 0/1 会让 `e(se_tau_rb)` 得到 1.85224259638682 而 Stata 是 1.85210831338565——7.3e-05 的相对误差，正好体现在打印的最后一位（1.8522 对 1.8521）。

在 `rdrobust_senate.dta` 上实测，每种配置六项量（h、b、tau、se、tau_bc、se_tau_rb），最差相对误差：triangular 1.1e-13、uniform 2.9e-14、epanechnikov 5.0e-13（p=1）；p=0 与 p=2 也都在 1e-12 以内。

**Stata 接受的十个 `bwselect` 取值全部支持。** `mserd`、`msetwo`、`msesum`、`msecomb1`、`msecomb2`、`cerrd`、`certwo`、`cersum`、`cercomb1`、`cercomb2`——Stata 对这十个都返回 rc=0。

其中四个是**每侧各自选带宽**（`msetwo`、`certwo`、`msecomb2`、`cercomb2`），因此 `h_l != h_r`、`b_l != b_r`。拟合、偏倚校正与两种方差都使用各自侧的值，结果对象通过 `bandwidth_left`/`bandwidth_right` 与 `bias_bandwidth_left`/`bias_bandwidth_right` 暴露它们；`bandwidth`/`bias_bandwidth` 仍报告两者中较大的那个，与 Stata 表头一致。

```python
fit = ws.RDRobust(df['vote'], df['margin'], cutoff=0.0, bwselect='msetwo').fit()
fit.bandwidth_left, fit.bandwidth_right     # 16.1698202, 18.1264625
```

在 `rdrobust_senate.dta` 上，十个选择器的 `tau`、`se`、`tau_bc`、`se_tau_rb` 都与 Stata 一致——六个池化选择器到 1e-13，`msetwo` 到其参考值的记录精度。

**协变量调整（`covs`）。** `RDRobust(..., covs=Z)` 复现 `rdrobust y x, covs(...)`：N 会降为所有协变量都非缺失的行（ senate 数据上是 1108 而不是 1297），带宽选择器能看到协变量，所以 h/b 与无协变量时不同（18.033/28.988 对 17.754/28.028），而协变量调整后的标准误来自把 `[Y, Z]` 的残差先按 `r_Y - gamma'r_Z` 组合再平方。打印表会增加 Stata 的 `Covariate-adjusted` 标题与 `Additional covariates included: k` 注明行。

**签名**

```python
ws.RDRobustResults(tau: 'float', cutoff: 'float', bandwidth: 'float', bias_bandwidth: 'float', nobs: 'int', nobs_left: 'int', nobs_right: 'int', nobs_effective_left: 'int', nobs_effective_right: 'int', order: 'int', bias_order: 'int', kernel: 'str', coef_covs: 'Any' = None, tau_bc: 'float | None' = None, se_tau_rb: 'float' = nan, pv_rb: 'float' = nan, ci_l_rb: 'float' = nan, ci_r_rb: 'float' = nan, se: 'float' = nan, z: 'float' = nan, pvalue: 'float' = nan, ci_lower: 'float' = nan, ci_upper: 'float' = nan, variance_matches_stata: 'bool' = False, outcome_name: 'str' = '', running_name: 'str' = '', vce: 'str' = 'nn', bwselect: 'str' = 'mserd', bandwidth_left: 'float' = nan, bandwidth_right: 'float' = nan, bias_bandwidth_left: 'float' = nan, bias_bandwidth_right: 'float' = nan, show_all: 'bool' = False, show_detail: 'bool' = False, nobs_covariates: 'float' = nan) -> None
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(3)
x = rng.uniform(-1, 1, size=800)
y = 0.8 * (x > 0) + 0.3 * x + rng.normal(scale=0.3, size=800)
result = ws.RDRobust(y, x, cutoff=0.0, order=1).fit()
print(round(result.tau, 4), round(result.se_tau_rb, 4))
```

**输出**

```text
None
```

### `RDSensitivityResults`

**Stata 指令:** `rdsensitivity y x, wlist(0.05 0.1 0.15) reps(200)`

窗口与效应量上的 p 值网格。`pvalues[window][effect]` 是 Stata `r(results)`（`effects x windows`）的转置。这些 p 值是置换估计，因此单次 Stata 运行只是一个随机抽样：`reps(200)` 时在 p≈0.5 附近标准误可达 0.035。

**签名**

```python
ws.RDSensitivityResults(*, windows: 'list[float]', effects: 'list[float]', pvalues: 'list[list[float]]', ci: 'tuple[float, float] | None', ci_level: 'float', reps: 'int', order: 'int') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(8)
x = rng.uniform(-1, 1, size=300)
y = 0.5 * (x > 0) + rng.normal(scale=0.5, size=300)
result = ws.rdsensitivity(y, x, windows=[0.3, 0.5], reps=100, seed=1)
print(type(result).__name__)
```

**输出**

```text
None
```

### `RDWinSelectResults`

**Stata 指令:** `rdwinselect y x, c(0) reps(200) seed(4)`

窗口表与推荐窗口。`recommended` 是推荐行的下标，按 ado 640 的规则：p 值首次跌破 `level` 之前的**最大**窗口。

**签名**

```python
ws.RDWinSelectResults(*, cutoff: 'float', windows: 'list[tuple[float, float]]', balance_pvalues: 'list[float]', binomial_pvalues: 'list[float]', counts_left: 'list[int]', counts_right: 'list[int]', recommended: 'int | None', level: 'float', reps: 'int', statistic: 'str') -> 'None'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(2)
running = rng.uniform(-1, 1, size=400)
covariate = running ** 2 + rng.normal(scale=0.1, size=400)
result = ws.rdwinselect(running, covariates=covariate.reshape(-1, 1), reps=100, seed=4)
print(len(result.windows), result.recommended)
```

**输出**

```text
None
```

### `RcmResults`

**Stata 指令:** `rcm`

`ws.rcm` 返回的对象：`att`、入选的 `predictors`、拟合的 `coefficients`、前后年份、实际与 `predicted` 路径，以及逐期 `effects`。

**签名**

```python
ws.RcmResults(att: 'float', unit: 'str', treatment_period: 'float', predictors: 'tuple[str, ...]', coefficients: 'np.ndarray', pre_years: 'np.ndarray', post_years: 'np.ndarray', actual: 'np.ndarray', predicted: 'np.ndarray', pre_actual: 'np.ndarray' = <factory>, pre_predicted: 'np.ndarray' = <factory>, method: 'str' = 'forward', estimate: 'str' = 'ols', criterion: 'str' = 'aicc', extra_regressors: "'Any | None'" = None, scope: "'tuple[int, int] | None'" = None, placebo_unit: "'Sequence[Any] | None'" = None, placebo_period: "'Sequence[float] | None'" = None, placebo: "'PlaceboResults | None'" = None) -> None
```

**示例**

```python
print('RcmResult is returned by ws.rcm; it needs a unit/time panel')
```

**输出**

```text
None
```

### `RdRobustResults`

**Stata 指令:** `rdrobust`

`rd_robust` 返回的对象：偏差校正后的点估计、标准误、z 统计量、p 值、置信界，以及产生它们的带宽。

**签名**

```python
ws.RdRobustResults(tau: 'float', cutoff: 'float', bandwidth: 'float', bias_bandwidth: 'float', nobs: 'int', nobs_left: 'int', nobs_right: 'int', nobs_effective_left: 'int', nobs_effective_right: 'int', order: 'int', bias_order: 'int', kernel: 'str', coef_covs: 'Any' = None, tau_bc: 'float | None' = None, se_tau_rb: 'float' = nan, pv_rb: 'float' = nan, ci_l_rb: 'float' = nan, ci_r_rb: 'float' = nan, se: 'float' = nan, z: 'float' = nan, pvalue: 'float' = nan, ci_lower: 'float' = nan, ci_upper: 'float' = nan, variance_matches_stata: 'bool' = False, outcome_name: 'str' = '', running_name: 'str' = '', vce: 'str' = 'nn', bwselect: 'str' = 'mserd', bandwidth_left: 'float' = nan, bandwidth_right: 'float' = nan, bias_bandwidth_left: 'float' = nan, bias_bandwidth_right: 'float' = nan, show_all: 'bool' = False, show_detail: 'bool' = False, nobs_covariates: 'float' = nan) -> None
```

**示例**

```python
r = ws.rd_robust(base.y.to_numpy(), base.x1.to_numpy(), bandwidth=0.5)
print(round(r.tau, 6))
```

**输出**

```text
None
```

### `RegFResults`

**Stata 指令:** `estat endogenous (regression form)`

`endog_regF_test` 返回的对象：基于回归的（Wooldridge）稳健得分统计量、自由度与 p 值。

**签名**

```python
ws.RegFResults(*, statistic: 'float', df_num: 'float', df_denom: 'float') -> 'None'
```

**示例**

```python
print('RegFResult is returned by endog_regf_test; see estat_endogenous for the command')
```

**输出**

```text
None
```

### `RegressionControlMethod`

**Stata 指令:** `rcm depvar predictors, unit() time() trunit() trperiod()`

回归控制法（HCW 风格）：对处理单位拟合处理前模型、外推反事实，给出 `att` 与入选预测变量。`method` 选择前向/后向搜索，`criterion` 选择信息准则。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.RegressionControlMethod(response: 'Any', predictors: 'Any', unit: 'Any', time: 'Any', *, treated_unit: 'Any', treatment_period: 'float', method: 'str' = 'forward', estimate: 'str' = 'ols', criterion: 'str' = 'aicc', extra_regressors: 'Any | None' = None, scope: 'tuple[int, int] | None' = None, placebo_unit: 'Sequence[Any] | None' = None, placebo_period: 'Sequence[float] | None' = None, selected: 'Sequence[Any] | None' = None, max_predictors: 'int | None' = None, counit: 'Sequence[Any] | None' = None, preperiod: 'Sequence[float] | None' = None, postperiod: 'Sequence[float] | None' = None) -> 'None'
```

**`RegressionControlMethod.fit`**

```python
RegressionControlMethod.fit(self, *, level: 'float | None' = None) -> 'RcmResults'
```

**示例**

```python
print('Rcm 需要单位-时间面板与 treated_unit/treatment_period；见 GUIDE')
```

**输出**

```text
None
```

### `RvfTable`

**Stata 指令:** `rvfplot (the returned table)`

残差对拟合值（Stata `rvfplot`），带一条水平参考线。两个数组 `fitted` 与 `residuals` 都被保留，以便不重新拟合即可重绘这张图。

**签名**

```python
ws.RvfTable(fitted: 'np.ndarray', residuals: 'np.ndarray', reference: 'float' = 0.0) -> None
```

**示例**

```python
from westata import RvfTable
import numpy as np
print(len(RvfTable(np.array([1.0, 2.0]), np.array([0.1, -0.1])).fitted))
```

**输出**

```text
None
```

### `RvpTable`

**Stata 指令:** `rvpplot (the returned table)`

残差对某个预测变量的取值（Stata `rvpplot`）。`reference` 是那条水平线的位置，通常为零。与 `rvf_table` 的区别在于横轴用的是该预测变量本身，而不是拟合值。

**签名**

```python
ws.RvpTable(predictor: 'str', values: 'np.ndarray', residuals: 'np.ndarray', reference: 'float' = 0.0) -> None
```

**示例**

```python
from westata import RvpTable
import numpy as np
print(RvpTable('x', np.array([1.0, 2.0]), np.array([0.1, 0.2])).predictor)
```

**输出**

```text
None
```

### `SUPPORTED_TYPES`

**Stata 指令:** `(the predict types registry)`

把模型名映射到其支持的 `predict` 类型的登记表。`ws.supported_types(name)` 是查询函数，本字典是其背后的原始表。

**示例**

```python
print(sorted(ws.SUPPORTED_TYPES)[:4])
```

**输出**

```text
None
```

### `SuestResults`

**Stata 指令:** `suest`

`ws.suest` 返回的堆叠结果：合并后的 `params`、跨模型的 `cov_params()`、`to_dict()`/`to_frame()`，以及作用于堆叠参数向量的 `test`/`lincom`。

**签名**

```python
ws.SuestResults(params: 'np.ndarray', covariance: 'np.ndarray', param_names: 'list[str]', models: 'int', n_observations: 'int', _df_resid: 'float' = 1.0, level: 'float' = 0.95, model_names: 'tuple[str, ...]' = ()) -> None
```

**示例**

```python
a = ws.Regress.from_formula('y ~ x1', base).fit()
b = ws.Regress.from_formula('x2 ~ x1', base).fit()
print(len(ws.suest([a, b]).params))
```

**输出**

```text
None
```

### `SummarizeResults`

**Stata 指令:** `estat summarize -- summarize of the estimation sample`

`estat summarize` 表格：对估计样本（而非整个数据框）的逐变量摘要。字段：`table`（以变量为索引、含 `Obs`、`Mean`、`Std. Dev.`、`Min`、`Max` 的 DataFrame）、`n_obs`（估计样本量）、`labels`、`clusters` 与 `noheader`。由于它摘要的是拟合实际使用的行，列出删除后其 `Obs` 列可能小于 `len(base)`。

**签名**

```python
ws.SummarizeResults(table: 'pd.DataFrame', n_obs: 'float', clusters: 'Mapping[str, Any] | None' = None, noheader: 'bool' = False, labels: 'Mapping[str, str] | None' = None, equation_groups: 'Mapping[str, str] | None' = None) -> 'None'
```

**示例**

```python
ws.estat_summarize(ws.Regress.from_formula('y ~ x1 + x2', base).fit()).to_frame()
```

**输出**

```text
            Obs      Mean  Std. Dev.       Min       Max
Variable                                                
y         200.0  1.020667   1.447346 -2.752204  4.881985
x1        200.0  0.057340   1.025868 -2.832134  3.278208
x2        200.0  0.063540   0.993631 -2.226171  3.259538
```

### `SummarizeTable`

**Stata 指令:** `summarize`

`ws.summarize` 返回的表格：每个变量一行，含 `Obs`、`Mean`、`Std. dev.`、`Min`、`Max`。`to_dict()`/`to_frame()` 取数，`str()` 打印 Stata 版式。

**签名**

```python
ws.SummarizeTable(rows: 'list[tuple[str, float, float, float, float, float]]') -> None
```

**示例**

```python
r = ws.summarize(base, ['y', 'x1'])
print(r.to_frame())
```

**输出**

```text
None
```

### `Synth`

**Stata 指令:** `synth depvar predictors, unit() time() trunit() trperiod()`

合成控制法：在处理前构造与处理单位匹配的供体权重，再给出处理后缺口与 `RMSPE`。优化器选项（`margin`、`sigf`、`bound`、`nested`、`allopt`）对应 `synth.ado`；纯图形选项会报错而非静默忽略。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.Synth(data: 'Any', unit: 'str', time: 'str', depvar: 'str', predictors: 'Sequence[str]', trunit: 'Any', trperiod: 'float', counit: 'Sequence[Any] | None' = None, xperiod: 'Sequence[float] | None' = None, mspeperiod: 'Sequence[float] | None' = None, resultsperiod: 'Sequence[float] | None' = None, customV: 'Sequence[float] | None' = None, unitnames: 'str | None' = None, margin: 'float' = 0.005, maxiter: 'int' = 1000, sigf: 'int' = 12, bound: 'float' = 10, nested: 'bool' = False, allopt: 'bool' = False, technique: 'str | None' = None, iterate: 'int | None' = None, nrtolerance: 'float | None' = None, nonrtolerance: 'bool' = False, difficult: 'bool' = False, search: 'str | None' = None, trace: 'bool' = False, keep: 'str | None' = None, replace: 'bool' = False, figure: 'bool' = False, placebo: 'bool' = False) -> 'None'
```

**`Synth.fit`**

```python
Synth.fit(self, *, level: 'float | None' = None) -> 'SynthResults'
```

**示例**

```python
panel = base.assign(unit=base.firm, period=base.year)
print('Synth 需要平衡面板与 trunit/trperiod；见 GUIDE 的完整示例')
```

**输出**

```text
None
```

### `Synth2`

**Stata 指令:** `synth2 depvar predictors, unit() time() trunit() trperiod()`

`synth2` v2.1.0 的合成控制：估计本身委托给 `synth`，额外选项（`placebo`、`loo`、`ctrlunit`、`preperiod`、`postperiod`）驱动推断块。frame/图形选项按设计规格明确拒绝。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.Synth2(data: 'Any', unit: 'str', time: 'str', depvar: 'str', predictors: 'Sequence[str]', trunit: 'Any', trperiod: 'float', counit: 'Sequence[Any] | None' = None, ctrlunit: 'Sequence[Any] | None' = None, preperiod: 'Sequence[float] | None' = None, postperiod: 'Sequence[float] | None' = None, xperiod: 'Sequence[float] | None' = None, mspeperiod: 'Sequence[float] | None' = None, customV: 'Sequence[float] | None' = None, nested: 'bool' = False, allopt: 'bool' = False, margin: 'float' = 0.005, maxiter: 'int' = 1000, sigf: 'int' = 12, bound: 'float' = 10, placebo: 'str | None' = None, loo: 'bool' = False, figure: 'bool' = False, nofigure: 'bool' = False, savegraph: 'str | None' = None, symbol: 'int' = 1, frame: 'str | None' = None, show: 'int | None' = None) -> 'None'
```

**`Synth2.fit`**

```python
Synth2.fit(self, *, level: 'float | None' = None) -> 'Synth2Results'
```

**示例**

```python
print('Synth2 需要平衡面板与 trunit/trperiod；见 GUIDE 的完整示例')
```

**输出**

```text
None
```

### `Synth2Results`

**Stata 指令:** `ereturn list -- the e() surface synth2 stores (synth's e() is wiped)`

保存 `synth2` 结果的冻结 dataclass（`synth` 的 e() 已被清空）。字段逐字对应 Stata 的 `e()`：标量 `N/T/T0/T1/K/J/rmse/r2/att`，矩阵 `bal`（K x 6）、`U_wt`、`V_wt`、`mspe`（仅空间安慰剂）、`pval`（仅空间安慰剂），轨迹 `Y_treated`/`Y_synthetic`/`time_index` 及 `gap` 属性，安慰剂字段（`placebo_probability`、`placebo_removed`、`mspe_names`、`time_placebo`），留一包络（`loo_min`/`loo_max`/`loo_effect_min`/`loo_effect_max`/`loo_n_runs`），以及审计字段（`synth_result`、`method`、`numerically_inactive`）。`summary()` 渲染紧凑的 Stata 风格报表。它不是 `StataResults`：不伪造 `params`、`bse`、`cov_params`、`df_resid`。`bal` 的 6 列为 `Vweight, Treated, ValueSyntheticControl, BiasSyntheticControl, ValueAverageControl, BiasAverageControl`；`Bias% = (Value/Treated - 1)*100`（ado:181）。

**签名**

```python
ws.Synth2Results(N: 'int', T: 'int', T0: 'int', T1: 'int', K: 'int', J: 'int', rmse: 'float', r2: 'float', att: 'float', bal: 'np.ndarray', U_wt: 'np.ndarray', V_wt: 'np.ndarray', mspe: 'np.ndarray | None' = None, pval: 'np.ndarray | None' = None, Y_treated: 'np.ndarray | None' = None, Y_synthetic: 'np.ndarray | None' = None, time_index: 'np.ndarray | None' = None, placebo_probability: 'float | None' = None, placebo_removed: 'tuple[Any, ...]' = (), mspe_names: 'tuple[str, ...]' = (), time_placebo: 'dict[float, dict[str, np.ndarray]]' = <factory>, loo_min: 'np.ndarray | None' = None, loo_max: 'np.ndarray | None' = None, loo_effect_min: 'np.ndarray | None' = None, loo_effect_max: 'np.ndarray | None' = None, loo_n_runs: 'int' = 0, loo_units: 'tuple[Any, ...]' = (), synth_result: 'SynthResults | None' = None, method: 'str' = 'regression', numerically_inactive: 'tuple[str, ...]' = ()) -> None
```

**示例**

```python
units = [1, 2, 3, 4, 5]
years = np.arange(1997, 2006)
u = np.repeat(units, len(years))
t = np.tile(years, len(units))
rng = np.random.default_rng(0)
x1 = 0.5 * u + rng.normal(size=len(u))
x2 = 0.2 * u + rng.normal(size=len(u))
y = 1.0 + 0.8 * x1 - 0.4 * x2 + 0.1 * (t - 1997) + 5.0 * (u == 1) * (t >= 2005) + rng.normal(size=len(u))
panel = pd.DataFrame({'unit': u, 'year': t, 'x1': x1, 'x2': x2, 'y': y})
res = ws.Synth2.from_variables(panel, unit='unit', time='year', depvar='y', predictors=['x1', 'x2'], trunit=1, trperiod=2005).fit()
res.bal
```

**输出**

```text
[[  0.757511   0.851994   1.094422  28.454142   1.70489  100.105787]
 [  0.242489   0.870713   0.700712 -19.524351   0.678917 -22.02742 ]]
```

### `SynthResults`

**Stata 指令:** `ereturn list -- the e() matrices synth stores`

承载 `synth` 结果的冻结数据类。字段名逐字对应 Stata 的 `e()` 矩阵：`V_matrix`（K x K 对角预测变量权重——注意没有普通的 `e(V)`）、`W_weights`、`X_balance`、`RMSPE`、`Y_treated`、`Y_synthetic`，都可通过 `e` 属性一并取得。`gap` 是处理效应路径 `Y_treated - Y_synthetic`，`summary()` 给出紧凑的 Stata 风格报告，`W_exact` 保留未舍入的 QP 解供诊断。它**不是** `StataResults`，因此没有 `params`、`bse` 或 `cov_params`。

**签名**

```python
ws.SynthResults(V_matrix: 'np.ndarray', W_weights: 'np.ndarray', X_balance: 'np.ndarray', RMSPE: 'float', Y_treated: 'np.ndarray', Y_synthetic: 'np.ndarray', unit_names: 'tuple[Any, ...]', predictor_names: 'tuple[str, ...]', time_index: 'np.ndarray', treated_unit: 'Any', treatment_period: 'float', T0: 'int', W_exact: 'np.ndarray', missing_warnings: 'tuple[str, ...]' = (), method: 'str' = 'regression', optimizer_settings: 'dict[str, float | int] | None' = None, qp_solver: 'str' = 'SLSQP', unit_labels: 'tuple[str, ...]' = (), unit_codes: 'tuple[Any, ...]' = (), numerically_inactive: 'tuple[str, ...]' = (), stata_predictor_names: 'tuple[str, ...]' = ()) -> None
```

**示例**

```python
units = [1, 2, 3, 4, 5]
years = np.arange(1997, 2006)
u = np.repeat(units, len(years))
t = np.tile(years, len(units))
rng = np.random.default_rng(0)
x1 = 0.5 * u + rng.normal(size=len(u))
x2 = 0.2 * u + rng.normal(size=len(u))
y = 1.0 + 0.8 * x1 - 0.4 * x2 + 0.1 * (t - 1997) + 5.0 * (u == 1) * (t >= 2005) + rng.normal(size=len(u))
panel = pd.DataFrame({'unit': u, 'year': t, 'x1': x1, 'x2': x2, 'y': y})
res = ws.Synth.from_variables(panel, unit='unit', time='year', depvar='y', predictors=['x1', 'x2'], trunit=1, trperiod=2005).fit()
res.V_matrix
```

**输出**

```text
[[0.757511 0.      ]
 [0.       0.242489]]
```

### `SzroeterResults`

**Stata 指令:** `estat szroeter`

单变量的 Szroeter 异方差检验结果：统计量、自由度与 p 值，以 `to_dict()` 形式给出。

**签名**

```python
ws.SzroeterResults(variable: 'str', statistic: 'float', pvalue: 'float', adjusted_pvalue: 'float | None' = None) -> None
```

**示例**

```python
r = ws.estat_szroeter(ws.Regress.from_formula('y ~ x1', base).fit(), variables=['x1'])
print(r.to_dict())
```

**输出**

```text
None
```

### `SzroeterTable`

**Stata 指令:** `estat szroeter (several variables)`

`estat_szroeter` 在同时检验多个变量时返回的表格：每个变量一行，用 `to_frame()` 取数。

**签名**

```python
ws.SzroeterTable(rows: 'list[SzroeterResults]', method: 'str' = 'noadjust') -> None
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r = ws.estat_szroeter(fit, variables=['x1', 'x2'])
print(r.to_frame())
```

**输出**

```text
None
```

### `TreatmentEffectsNnmatch`

**Stata 指令:** `teffects nnmatch (depvar) (treatment) (covariates)`

按马氏距离做最近邻匹配，带 Abadie-Imbens 式偏差校正。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.TreatmentEffectsNnmatch(response: 'Any', treatment: 'Any', covariates: 'Any', *, nneighbor: 'int' = 1, caliper: 'float | None' = None, tie_tolerance: 'float' = 1e-10, weights: 'Any' = None, weight_type: 'str | None' = None, estimand: 'str' = 'ate') -> 'None'
```

**`TreatmentEffectsNnmatch.fit`**

```python
TreatmentEffectsNnmatch.fit(self, *, level: 'float | None' = None) -> 'Any'
```

**示例**

```python
r = ws.TreatmentEffectsNnmatch.from_variables('y', 'd', base.assign(d=(base.y > 0).astype(int)), covariates=['x1', 'x2']).fit()
print(round(float(r.estimate), 6))
```

**输出**

```text
None
```

### `TreatmentEffectsPsmatch`

**Stata 指令:** `teffects psmatch (depvar) (treatment) (covariates)`

倾向得分匹配（ATET）：倾向得分来自处理变量对协变量（含截距）的 logit。第 k 小距离处的并列会**全部**纳入，因此实际匹配数可能超过 `nneighbor`。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.TreatmentEffectsPsmatch(response: 'Any', treatment: 'Any', covariates: 'Any', *, nneighbor: 'int' = 1, tie_tolerance: 'float' = 1e-09, outcome: 'str' = '', caliper: 'float | None' = None, treatment_model: 'str' = 'logit', fweight: 'Any' = None, nn_variance: 'int' = 2, estimand: 'str' = 'ate', psm_adjustment: 'bool' = True, covariate_names: 'Any' = None, vce: 'str' = 'robust', level: 'float' = 0.95, noci: 'bool' = False, nopvalues: 'bool' = False, pstolerance: 'float' = 1e-05, generate: 'str | None' = None, control: 'Any' = None, tlevel: 'Any' = None, variance: 'bool' = True, hetprobit_covariates: 'Any' = None) -> 'None'
```

**`TreatmentEffectsPsmatch.fit`**

```python
TreatmentEffectsPsmatch.fit(self, *, level: 'float | None' = None) -> 'PsmatchResults'
```

**示例**

```python
r = ws.TreatmentEffectsPsmatch.from_variables('y', 'd', base.assign(d=(base.y > 0).astype(int)), covariates=['x1']).fit()
print(round(float(r.ate), 6))
```

**输出**

```text
None
```

### `TreatmentEffectsRa`

**Stata 指令:** `teffects ra (depvar covariates) (treatment)`

回归调整处理效应：每个处理臂拟合一条结果方程，将反事实在样本上平均。返回 `ate`/`atet`、潜在结果均值（`po_0`、`po_1`）与标准误；`estimand="atet"` 切到处理组效应。`fit()` 不接受 `cov_type`：Stata 该命令没有 `vce()` 选项，方差是估计量的一部分；构造入口是 `from_variables(...)` 而非 `from_formula(...)`，因为 Stata 用变量列表（R2.7、R3.2）。

**签名**

```python
ws.TreatmentEffectsRa(response: 'Any', treatment: 'Any', covariates: 'Any', *, estimand: 'str' = 'ate', add_constant: 'bool' = True, fweight: 'Any' = None, pweight: 'Any' = None) -> 'None'
```

**`TreatmentEffectsRa.fit`**

```python
TreatmentEffectsRa.fit(self, *, level: 'float' = 0.95) -> 'TreatmentEffectsRaResults'
```

**示例**

```python
r = ws.TreatmentEffectsRa.from_variables('y', 'd', base.assign(d=(base.y > 0).astype(int)), covariates=['x1']).fit()
print(round(float(r.ate), 6))
```

**输出**

```text
None
```

### `TreatmentEffectsRaResults`

**Stata 指令:** `teffects ra`

`treatment_effects_ra` 返回的对象：回归调整得到的 ATE/ATET 估计，含标准误、z 统计量、p 值与置信界。

**签名**

```python
ws.TreatmentEffectsRaResults(ate: 'float', po_0: 'float', po_1: 'float', atet: 'float', nobs: 'int', treated: 'int', estimate: 'float', estimand: 'str', se: 'float' = nan, z: 'float' = nan, pvalue: 'float' = nan, ci_lower: 'float' = nan, ci_upper: 'float' = nan, variance_matches_stata: 'bool' = False) -> None
```

**示例**

```python
r = ws.treatment_effects_ra(base.y.to_numpy(), base.yb.to_numpy(), base[['x1']].to_numpy())
print(round(r.estimate, 6))
```

**输出**

```text
None
```

### `VARResults`

**Stata 指令:** `var`

拟合好的 VAR：`params` 是 Stata 的逐方程系数**表**（DataFrame，不是一维向量），另有 `bse`、`sigma_u`、`cov_params()`、`e`，以及 `irf()`、`fevd()`、`granger_causality()`。它不是 `StataResults`。

**签名**

```python
ws.VARResults(_result: 'Any', names: 'list[str]', lags: 'int', trend: 'str', ml: 'bool' = True, cov_type: 'str' = 'unadjusted', time: 'Any' = None, exog_names: 'tuple[str, ...]' = ()) -> None
```

**示例**

```python
r = ws.VAR(base[['y', 'x1']].to_numpy(), lags=1).fit()
print(r.params.shape)
```

**输出**

```text
None
```

### `VECMResults`

**Stata 指令:** `vec`

拟合后的 VECM：`alpha` 与 `beta` 块、`cov_params()`、`conf_int()`、`summary()` 及底层 statsmodels 结果。`summary()` 与 `__str__` 共用同一协整 `_cons`，两者都与 Stata 一致。协整块的 `chi2` 是已接受的差异（联合 Wald 对对角和）；详见 `VECM` 条目。

**签名**

```python
ws.VECMResults(raw: 'Any', names: 'list[str]', lags: 'int', coint_rank: 'int', deterministic: 'str', endog: 'Any' = None) -> None
```

**示例**

```python
r = ws.VECM(base[['y', 'x1']].to_numpy(), coint_rank=1, lags=2).fit()
print(r.conf_int().shape)
```

**输出**

```text
None
```

### `VarBasic`

**Stata 指令:** `varbasic dlny, lags(1) irf`

`varbasic` 的类形式：`Varbasic(data, 'dlny').fit()` 与 `varbasic(data, 'dlny')` 等价，同样支持 `subset`。

**签名**

```python
ws.VarBasic(data: 'pd.DataFrame', variables: 'Sequence[str] | str', *, lags: "'int | Sequence[int]'" = (1, 2), trend: 'str' = 'c', time: 'str | None' = None, subset: "'Any | None'" = None) -> 'None'
```

**`VarBasic.fit`**

```python
VarBasic.fit(self, *, level: 'float | None' = None) -> 'IrfResults'
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.VarBasic(frame, 'dlny', lags=1, time='t').fit()
```

**输出**

```text
None
```

### `VarGrangerResults`

**Stata 指令:** `vargranger`

Granger 因果检验表：每个（被引起、引起）对一行，含 Wald 卡方、自由度与 p 值。`str()` 打印 Stata 的框线表。

**签名**

```python
ws.VarGrangerResults(rows: 'list[_Row]', equations: 'tuple[str, ...]', separator: 'int | None' = None) -> None
```

**示例**

```python
r = ws.var_granger(ws.VAR(base[['y', 'x1']].to_numpy(), lags=1).fit())
print(len(r.rows))
```

**输出**

```text
None
```

### `VarSocResults`

**Stata 指令:** `varsoc`

滞后阶选择表：每个候选滞后一行，含 Stata 打印的 AIC、HQIC、SBIC、FPE。`to_frame()` 取数。

**签名**

```python
ws.VarSocResults(rows: 'tuple[VarSocRow, ...]', nobs: 'int', equations: 'int', sample_start: 'int', sample_end: 'int', names: 'tuple[str, ...]' = (), exog_names: 'tuple[str, ...]' = (), constant: 'bool' = True) -> None
```

**示例**

```python
r = ws.var_select_order(base[['y', 'x1']].to_numpy(), maxlag=3)
print(r.to_frame())
```

**输出**

```text
None
```

### `VarStableResults`

**Stata 指令:** `varstable`

对拟合 VAR 的稳定性检验：伴随矩阵特征值以及过程是否稳定。`to_frame()` 给出特征值表。`plot()` 画出 Stata `varstable, graph` 的那张图：每个特征值在复平面上的一个点（横轴实部、纵轴虚部），背后是单位圆——落在圆上或圆外正是稳定性被破坏的情形。因此二元 VAR(2) 显示**四个**点，伴随矩阵每个根一个，而不是每个方程一个。可选：`ax=` 画入已有坐标轴、`figsize=`、`labels=True`（模，即 Stata 的 `modlabel`）或 `labels="distance"`（Stata 的 `dlabel`）、`title=`、`grid=`、`unit_circle=False`。`matplotlib` 在方法内部才导入，因此仍是可选依赖（`pip install "westata[plot]"`）。

**签名**

```python
ws.VarStableResults(eigenvalues: 'tuple[complex, ...]', modulus: 'tuple[float, ...]') -> None
```

**示例**

```python
r = ws.var_stable(ws.VAR(base[['y', 'x1']].to_numpy(), lags=1).fit())
print(r.to_frame())
```

**输出**

```text
None
```

### `VarWleResults`

**Stata 指令:** `varwle`

对拟合 VAR 的 Wald 滞后排除检验：`by_equation()` 返回逐方程统计量，每个滞后与方程一行。

**签名**

```python
ws.VarWleResults(rows: 'tuple[VarWleRow, ...]', equations: 'tuple[str, ...]') -> None
```

**示例**

```python
r = ws.var_wle(ws.VAR(base[['y', 'x1']].to_numpy(), lags=2).fit())
print(len(r.by_equation()))
```

**输出**

```text
None
```

### `VecRankResults`

**Stata 指令:** `vecrank`

协整秩检验表：每个零假设秩一行，含迹统计量、最大特征值统计量及其临界值。`to_frame()` 取数。

**签名**

```python
ws.VecRankResults(rows: 'tuple[VecRankRow, ...]', nobs: 'int', lags: 'int', equations: 'int', deterministic: 'str' = 'constant', show_max: 'bool' = False, notrace: 'bool' = False, ic: 'bool' = False, level99: 'bool' = False) -> None
```

**示例**

```python
r = ws.vec_rank(base[['y', 'x1']].to_numpy(), lags=2)
print(r.to_frame().head(2))
```

**输出**

```text
None
```

### `VecStableResults`

**Stata 指令:** `vecstable`

对拟合 VECM 的稳定性检验：伴随矩阵特征值及其模。`to_frame()` 给出表格。

**签名**

```python
ws.VecStableResults(eigenvalues: 'tuple[complex, ...]', modulus: 'tuple[float, ...]') -> None
```

**示例**

```python
r = ws.vec_stable(ws.VECM(base[['y', 'x1']].to_numpy(), coint_rank=1, lags=2).fit())
print(r.to_frame())
```

**输出**

```text
None
```

### `WeakRobustResults`

**Stata 指令:** `estat weakrobust`

弱工具稳健推断结果：Anderson-Rubin 的 `statistic`、`df`、F 形式以及 p 值。

**签名**

```python
ws.WeakRobustResults(test: 'str', statistic: 'float', f_statistic: 'float', df: 'float', df_denom: 'float', pvalue: 'float', interval: 'tuple[float, float] | None' = None, level: 'float' = 0.95, coefficient: 'float' = nan, test_name: 'str' = '') -> None
```

**示例**

```python
print('WeakRobustResult is returned by estat_weakrobust; see its entry')
```

**输出**

```text
None
```

### `ac_table`

**Stata 指令:** `ac`

`ac`：带 Bartlett 置信带的自相关。`level` 是**分数**（0.95），这是本包约定；Stata 写作 `level(95)`。返回 `AcTable`，其 `.plot()` 画出 correlogram。

**签名**

```python
ws.ac_table(data: 'Any', *, column: 'str | None' = None, lags: 'int | None' = None, level: 'float' = 0.95) -> 'AcTable'
```

**示例**

```python
import numpy as np, westata as ws
series = np.random.default_rng(2).normal(size=150)
print(round(float(ws.ac_table(series, lags=4).values[0]), 4))
```

**输出**

```text
None
```

### `acpr_table`

**Stata 指令:** `acprplot`

`acprplot predictor`：增广成分加残差图。在 `regress price mpg weight` 之后，增广项加上 `b_j * (x_j - mean(x_j))`，故纵坐标是它加上普通成分加残差——Stata 这样画是为了抵消普通版本在预测变量取值两端出现的收缩。

**签名**

```python
ws.acpr_table(result: 'Any', predictor: 'str') -> 'AcprTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(6)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80)})
fitted = ws.Regress.from_formula('y ~ x', frame).fit()
print(ws.acpr_table(fitted, 'x').predictor)
```

**输出**

```text
None
```

### `adjust_pvalues`

**Stata 指令:** `(no Stata equivalent -- the mtest() adjustment arithmetic)`

对一组 p 值做多重检验校正，方法取 Stata `mtest()` 提供的那些。返回同长度数组；合法拼写见 `MTEST_METHODS`。

**签名**

```python
ws.adjust_pvalues(pvalues: 'Sequence[float]', method: 'str') -> 'np.ndarray'
```

**示例**

```python
print(ws.adjust_pvalues([0.01, 0.04, 0.03], 'holm'))
```

**输出**

```text
None
```

### `av_table`

**Stata 指令:** `avplot`

`avplot predictor`：某个预测变量的 added-variable 图。两个轴都是残差——预测变量对其余预测变量回归的残差，以及响应对同一组预测变量回归的残差——这才使它成为偏回归杠杆图，而不是原始变量的散点图。

**签名**

```python
ws.av_table(result: 'Any', predictor: 'str') -> 'AvPlotTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(7)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80), 'z': rng.normal(size=80)})
fitted = ws.Regress.from_formula('y ~ x + z', frame).fit()
print(ws.av_table(fitted, 'x').predictor)
```

**输出**

```text
None
```

### `avplots_table`

**Stata 指令:** `avplots`

`avplots`：每个预测变量一个 added-variable 面板，合并为一张图。`predictors=None` 取拟合设计中的全部预测变量。

**签名**

```python
ws.avplots_table(result: 'Any', predictors: 'Sequence[str] | None' = None) -> 'AvPlotsTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(8)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80), 'z': rng.normal(size=80)})
fitted = ws.Regress.from_formula('y ~ x + z', frame).fit()
print(len(ws.avplots_table(fitted).panels))
```

**输出**

```text
None
```

### `breitung`

**Stata 指令:** `xtunitroot breitung`

运行 Breitung 面板单位根检验。与 `fisher` 不同，它**合并**各面板，故假定它们共享同一个根；与 `harris_tzavalis` 不同，它**消除**附带趋势偏误而非事后修正，这正是它不需要偏误调整常数的原因。

**签名**

```python
ws.breitung(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 0) -> 'BreitungResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 21) for t in range(1, 21)],
                     columns=['id', 't', 'y'])
print(round(float(ws.breitung(frame, 'y', 'id', 't').statistic), 4))
```

**输出**

```text
None
```

### `correlogram`

**Stata 指令:** `ac / pac`

自相关与偏自相关图：Stata 的 `ac` 与 `pac`。两者都**画图**并带置信带，都不返回数据，故数字只能从图上恢复——这正是本包改为提供返回数值的 `ac_table`/`pac_table` 的原因。

**示例**

```python
import westata as ws
print(hasattr(ws, 'ac_table'), hasattr(ws, 'pac_table'))
```

**输出**

```text
None
```

### `cpr_table`

**Stata 指令:** `cprplot`

`cprplot predictor`：某个预测变量的成分加残差图。纵坐标是 `b_j * x_j + residual`——该变量的拟合贡献加上整个模型的残差——故散点中的弯曲就是线性项漏掉的部分。

**签名**

```python
ws.cpr_table(result: 'Any', predictor: 'str') -> 'CprTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(5)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80)})
fitted = ws.Regress.from_formula('y ~ x', frame).fit()
table = ws.cpr_table(fitted, 'x')
print(table.predictor, len(table.values))
```

**输出**

```text
None
```

### `df_gls`

**Stata 指令:** `dfgls varname`

`ws.df_gls` 是 DF-GLS（Elliott-Rothenberg-Stock）单位根检验：经 GLS 去趋势的 Dickey-Fuller，在接近单位根时比普通 ADF 有更好的功效。报告的统计量与临界值来自 ERS 表，而非 Dickey-Fuller 表。

**签名**

```python
ws.df_gls(series: 'Any', *, maxlag: 'int | None' = None, trend: 'bool' = True, name: 'str' = '', ers: 'bool' = False, **legacy: 'Any') -> 'DFGLSResults'
```

**示例**

```python
print(ws.df_gls(base['y'].to_numpy()))
```

**输出**

```text
None
```

### `dfuller`

**Stata 指令:** `dfuller y, lags(2)`

增广 Dickey-Fuller 单位根检验，采用 Stata 的拼写。`unitroot` 的薄封装：`dfuller(y, trend=True)` 等价于 `unitroot(y, test='adf', regression='ct')`，不带选项时 `regression='c'`，显式给 `regression=` 会覆盖 `trend`。`lags=` 对应 Stata 的 `lags(#)`（默认零阶滞后）。返回 `UnitRootResult`，打印形式为 Stata 的 Dickey-Fuller 表，统计量存于 `r(Zt)`，MacKinnon p 值存于 `r(p)`。

**签名**

```python
ws.dfuller(endog: 'Any', *, trend: 'bool' = False, lags: 'int | None' = None, autolag: 'str | None' = None, regression: 'str | None' = None, drift: 'bool' = False, regress: 'bool' = False) -> 'UnitRootResults'
```

**示例**

```python
ws.dfuller(base['y'], lags=2)
```

**输出**

```text

Augmented Dickey–Fuller test for unit root
Variable: y                               Number of obs  = 197
                                          Number of lags =   2

H0: Random walk without drift, d = 0

                                       Dickey–Fuller
                   Test      -------- critical value ---------
              statistic           1%           5%          10%
--------------------------------------------------------------
 Z(t)            -6.706       -3.478       -2.884       -2.574
--------------------------------------------------------------
MacKinnon approximate p-value for Z(t) = 0.0000.
```

### `diagnostic_plots`

**Stata 指令:** `rvfplot / rvpplot / avplot / avplots / cprplot / acprplot / lvr2plot`

Stata 为 `regress` 后估计附带的七张诊断图，集中在一个模块里：`rvfplot`、`rvpplot`、`avplot`、`avplots`、`cprplot`、`acprplot` 与 `lvr2plot`。每一张都可通过 `*_table(result)` 构造，其结果带 `.plot()`。

**示例**

```python
import westata as ws
print(hasattr(ws, 'rvf_table'), hasattr(ws, 'avplots_table'))
```

**输出**

```text
None
```

### `endog_regf_test`

**Stata 指令:** `estat endogenous (robust regression form)`

基于回归的稳健内生性得分检验，由 IV 拟合的结构信息构造。这是 `estat endogenous` 在稳健 VCE 下所跑的形式；命令级入口是 `estat_endogenous(result)`。

**签名**

```python
ws.endog_regf_test(structure: 'dict[str, Any]', response: 'np.ndarray', *, cov_type: 'str' = 'nonrobust', cluster_labels: 'Sequence[Any] | None' = None, tested: 'Sequence[str] | None' = None) -> 'RegFResults'
```

**示例**

```python
print('endog_regf_test takes an iv_structure dict; use estat_endogenous on a fitted result')
```

**输出**

```text
None
```

### `endog_score_test`

**Stata 指令:** `estat endogenous (score form)`

由残差计算的稳健内生性得分检验。与 `endog_regf_test` 一样，这是 `estat endogenous` 的内部实现；请直接对已拟合的 IV 结果调用该命令。

**签名**

```python
ws.endog_score_test(structure: 'dict[str, Any]', resid: 'np.ndarray', response: 'np.ndarray', *, hac: 'bool' = False, lags: 'int' = 0, tested: 'Sequence[str] | None' = None) -> 'EndogScoreResults'
```

**示例**

```python
print('endog_score_test takes an iv_structure dict; use estat_endogenous on a fitted result')
```

**输出**

```text
None
```

### `estat_bdecomp`

**Stata 指令:** `estat bdecomp`

`estat bdecomp`：把**交错**设计的 ATET 分解为各采纳群组与永不处理组之间的 2x2 比较。实测（StataNow 19.5，40×10，群组在 `t = 4` 与 `t = 7`，另有永不处理组）：ATET 为 `.5623546`，其中 `4 vs never treated` 为 `.58557932`（权重 `.325581`）、`7 vs never treated` 为 `.59942832`（权重 `.372093`），另有两条群组对群组的格子。**2x2 的定义是测量出来的，不是猜的。**

**签名**

```python
ws.estat_bdecomp(data: 'pd.DataFrame', outcome: 'str', treatment: 'str', *, group: 'str', time: 'str', covariates: 'Sequence[str] | None' = None) -> 'dict[str, Any]'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
rows = []
for unit in range(1, 41):
    adopt = 4 if unit <= 10 else (7 if unit <= 20 else None)
    for period in range(1, 11):
        d = 1.0 if adopt is not None and period >= adopt else 0.0
        x = rng.normal()
        rows.append((unit, period, 1.0 + 0.5 * x + 0.6 * d + rng.normal(), d, x))
frame = pd.DataFrame(rows, columns=['id', 't', 'y', 'd', 'x'])
outcome = ws.estat_bdecomp(frame, 'y', 'd', group='id', time='t', covariates=['x'])
print(round(float(outcome['atet']), 4), len(outcome['cells']))
```

**输出**

```text
None
```

### `estat_bootstrap`

**Stata 指令:** `estat bootstrap, all`

`estat bootstrap, all`：Stata 为自助法结果打印的四种区间。Stata 在估计表中给出正态区间，并通过这个子命令提供百分位、偏差校正与 BCa 区间。实测（StataNow 19.5，200 行，50 次重抽，`seed 1`，`bootstrap: regress y x`）：plain 与 `bca` 都报 `se .06314203` 与区间 `[.4271537, .6746659]`——那是**正态**区间——而 `estat bootstrap, all` 额外给出 BCa 区间 `[.4332325, .6533967]`。故 `bca` 是一种**区间类型**，不是方差开关。

**签名**

```python
ws.estat_bootstrap(model: "'Bootstrap'", fitted: 'Any' = None, *, level: 'float' = 0.95, include_bca: 'bool' = False) -> 'dict[str, Any]'
```

**示例**

```python
import inspect, westata as ws
print('include_bca' in inspect.signature(ws.estat_bootstrap).parameters)
```

**输出**

```text
None
```

### `estat_granger`

**Stata 指令:** `estat granger`

`didregress`/`xtdidregress` 之后的无预期效应检验（Stata `estat granger`），原假设是「处理开始前没有效应」。对第一个之后的每个预处理期 `t`，插入安慰剂指示变量 `F_t = (timevar >= t) if treat == 1`，然后在吸收组效应的 `i.timevar` 与 `i.treatpost` 上联合检验它们，遵循 `_did_test.ado:212-235`。可通过 `ws.estat_granger(result)` 或 `result.estat_granger()` 调用。**自由度与 Stata 精确相同**——60×15 夹具上为 `F(6, 59)`——而统计量是 `0.59` 对 Stata 的 `0.38`。残差来自 `_abs_hat_correct`，其定义在 `lmataado.mlib` 内。

**签名**

```python
ws.estat_granger(result: 'Any') -> 'dict[str, float]'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
rows = []
for unit in range(1, 41):
    adopt = 4 if unit <= 10 else (7 if unit <= 20 else None)
    for period in range(1, 11):
        d = 1.0 if adopt is not None and period >= adopt else 0.0
        x = rng.normal()
        rows.append((unit, period, 1.0 + 0.5 * x + 0.6 * d + rng.normal(), d, x))
frame = pd.DataFrame(rows, columns=['id', 't', 'y', 'd', 'x'])
model = ws.DIDRegress.from_formula('y', 'd', frame, group='id', time='t', covariates=['x'])
outcome = ws.estat_granger(model.fit())
print(no_anticipation := round(outcome['statistic'], 4))
```

**输出**

```text
None
```

### `estat_ptrends`

**Stata 指令:** `estat ptrends`

`didregress`/`xtdidregress` 拟合的平行趋势检验：比较处理组与对照组的处理前趋势，返回统计量、自由度与 p 值。

**签名**

```python
ws.estat_ptrends(result: 'Any') -> 'dict[str, float]'
```

**示例**

```python
print('estat_ptrends requires a didregress fit; see ws.DIDRegress for how to build one')
```

**输出**

```text
None
```

### `etable_as_stata`

**Stata 指令:** `esttab m1 m2, se r2 mtitle`

把 `etable` 按 Stata `esttab` 的打印形式渲染出来。它是 `render_esttab` 的便捷封装，转发 `model_names`、`digits`、`se`、`stars` 与 `stats`；`etable` 本身返回数据框（对程序更有用），而本函数返回与 Stata 对比所需的精确文本。两者刻意并存——互不替代。

**签名**

```python
ws.etable_as_stata(results: 'Sequence[Any]', *, model_names: 'Sequence[str] | None' = None, digits: 'int' = 3, se: 'bool' = True, stars: 'bool' = True, stats: 'Sequence[tuple[str, str]] | None' = None) -> 'str'
```

**示例**

```python
m1 = ws.Regress.from_formula('y ~ x1', base).fit()
m2 = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
ws.etable_as_stata([m1, m2], model_names=['m1', 'm2'], stats=[('N', 'nobs'), ('R-sq', 'r2')])
```

**输出**

```text

--------------------------------------------
                      (1)             (2)   
                       m1              m2   
                        y               y   
--------------------------------------------
x1                  0.843***        0.841***
                 (0.0804)        (0.0725)   

x2                                 -0.512***
                                 (0.0748)   

_cons               0.972***        1.005***
                 (0.0824)        (0.0744)   
--------------------------------------------
N                     200             200   
R-sq                0.357           0.480   
--------------------------------------------
Standard errors in parentheses
* p<0.05, ** p<0.01, *** p<0.001
```

### `fcast_compute`

**Stata 指令:** `fcast compute`

Stata 的 `fcast compute`（`var` 或 `vec` 之后）：动态预测及其标准误与置信界。它写出的变量与 Stata 相同——`prefix` + 变量名，再加 `_se`/`_lb`/`_ub`（**不是** `_lo`/`_hi`，帮助文件的散文极易误读成后者）。`steps=` 即 `step(#)`；`dynamic=` 即 `dynamic()`，**负值**表示进入估计样本（Stata 允许）。点预测与 Stata 精确一致（`5.55e-16`）。标准误按 `_varfstd` 的闭式实现（`__varfcast_fcast.ado` 末尾 Note 1 的伪代码）：六个活体捕获（VAR(1)、VAR(2)、稀疏 `lags(2)` 与持久性 macro_swatson VAR(2)）的点预测、标准误与置信界全部与 Stata **逐位一致**（最大 2e-14）。

**签名**

```python
ws.fcast_compute(result: 'Any', prefix: 'str', *, steps: 'int' = 1, dynamic: 'int | None' = None, level: 'float' = 0.95, nose: 'bool' = False, differences: 'bool' = False, observed: 'Any' = None, start_row: 'int | None' = None) -> 'FcastResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 120
y1 = np.zeros(n)
y2 = np.zeros(n)
for t in range(1, n):
    y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
frame = pd.DataFrame({'y1': y1, 'y2': y2})
fitted = ws.VAR(frame, lags=2).fit()
outcome = ws.fcast_compute(fitted, 'f_', steps=2)
print(list(outcome.to_frame().columns))
```

**输出**

```text
None
```

### `fcast_graph`

**Stata 指令:** `fcast graph`

`fcast graph`：把 `fcast compute` 产生的预测画出来，每个预测变量一个面板。Stata 的 `noci` 在这里是 `confidence_bands=False`，因为本包为开关取正面命名（`irf_graph` 处理 Stata 的 `noci` 用同样方式）。`observed=` 叠加实际观测值；`differences=True` 画一阶差分预测，只有 `vec` 拟合才有，且隐含不画置信带。

**签名**

```python
ws.fcast_graph(result: 'FcastResultss', *, variables: 'Sequence[str] | None' = None, confidence_bands: 'bool' = True, observed: 'Any' = None, differences: 'bool' = False, same_y: 'bool' = True, grid: 'bool' = True, figsize: 'tuple[float, float] | None' = None, save: 'str | None' = None, ax: 'Any' = None, title: 'str | None' = None) -> 'Any'
```

**示例**

```python
import matplotlib
matplotlib.use('Agg')
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 80
y1 = np.zeros(n)
y2 = np.zeros(n)
for t in range(1, n):
    y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
outcome = ws.VAR(pd.DataFrame({'y1': y1, 'y2': y2}), lags=2).fit().fcast('f_', step=3)
print(len(ws.fcast_graph(outcome).axes))
```

**输出**

```text
None
```

### `fisher`

**Stata 指令:** `xtunitroot fisher`

运行 Fisher 型面板单位根检验，它**合并各面板的 p 值**而非合并系数。`method` 选择面板内的检验：`"dfuller"`（默认，对应 Stata 的 `dfuller` 选项）或 `"pperron"`。由于不合并任何系数，各面板不必同质——这正是它相对于 `breitung` 与 `harris_tzavalis` 的要点。

**签名**

```python
ws.fisher(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, noconstant: 'bool' = False, lags: 'int' = 1, method: 'str' = 'dfuller') -> 'FisherResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 21) for t in range(1, 21)],
                     columns=['id', 't', 'y'])
print(round(float(ws.fisher(frame, 'y', 'id', 't').inverse_chi_squared), 4))
```

**输出**

```text
None
```

### `format_ereturn_list`

**Stata 指令:** `ereturn list`

Stata `ereturn list` 的四个块：scalars、macros、matrices、functions——顺序固定，每块后跟一个空行。标量与宏用**不同的分隔符**（` =  ` 两个空格 对 一个空格加冒号），两块按**类型**划分：字符串进 macros、数字进 scalars，因此以后新增的宏不会被错误归档。标量值打印至多 16 位有效数字，无前导零、无尾随零。

**签名**

```python
ws.format_ereturn_list(result: 'Any') -> 'str'
```

**示例**

```python
ws.format_ereturn_list(ws.Regress.from_formula('y ~ x1', base).fit())
```

**输出**

```text

scalars:
                  e(N) =  200
              e(sum_w) =  200
               e(df_m) =  1
               e(df_r) =  198
                  e(F) =  109.7490736414687
                 e(r2) =  .3566186969885982
               e(rmse) =  1.163859236421547
                e(mss) =  148.6626185459396
                e(rss) =  268.2045277963416
               e(r2_a) =  .3533692964683386
                 e(ll) =  -313.1309552730224
               e(ll_0) =  -357.2327276994888
               e(rank) =  2

macros:
              e(title) : "Linear regression"
          e(marginsok) : "XB default"
                e(vce) : "ols"
             e(depvar) : "y"
                e(cmd) : "regress"
         e(properties) : "b V"
            e(predict) : "regres_p"
              e(model) : "ols"
          e(estat_cmd) : "regress_estat"

matrices:
                  e(b) :  1 x 2
                  e(V) :  2 x 2
               e(beta) :  1 x 1

functions:
             e(sample)
```

### `hadri`

**Stata 指令:** `xtunitroot hadri`

运行 Hadri 面板**平稳性**检验。**注意方向**：原假设是平稳，故**小** p 值意味着面板**有**单位根——与本族其他检验相反，那些的原假设是单位根。实测（StataNow 19.5，25 组，`T = 20`）：`r(z)` 为 `.1652457169`，本包逐位复现；`T = 40` 时两者均为 `1.4220735195`。Stata 的 `r(lm)` 是缺失值，故 `z` 是唯一可比的量。

**签名**

```python
ws.hadri(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, robust: 'bool' = False, hac_lags: 'int | None' = None, kernel: 'str | None' = None) -> 'HadriResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 21) for t in range(1, 21)],
                     columns=['id', 't', 'y'])
print(round(float(ws.hadri(frame, 'y', 'id', 't').statistic), 6))
```

**输出**

```text
None
```

### `harris_tzavalis`

**Stata 指令:** `xtunitroot ht`

运行 Harris-Tzavalis 面板单位根检验。它与 `breitung` 一样合并，但假定各面板**同质**，再对固定 T 引入的偏误做修正——该修正及其原假设矩对小 T 列表给出，这正是当 T 短到其他检验失去功效时本检验仍可用的原因。

**签名**

```python
ws.harris_tzavalis(data: 'pd.DataFrame', variable: 'str', entity: 'str', time: 'str', *, trend: 'bool' = False, constant: 'bool' = True, altt: 'bool' = False) -> 'HarrisTzavalisResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
frame = pd.DataFrame([(u, t, rng.normal()) for u in range(1, 21) for t in range(1, 21)],
                     columns=['id', 't', 'y'])
print(round(float(ws.harris_tzavalis(frame, 'y', 'id', 't').statistic), 4))
```

**输出**

```text
None
```

### `irf_cgraph`

**Stata 指令:** `irf cgraph`

组合成多面板——Stata 的 `irf cgraph`，`irf` 绘图家族中的第三个成员。三者只在**布局**上不同，这也正是它们容易被混淆的原因：`irf graph` 为每个 (冲击, 响应) 组合画一个子图；`irf ograph` 把多条统计量叠到**同一**坐标轴；`irf cgraph` 把多个 **spec** 组合成一张图的多个子图，而单个 spec 本身可以带多条统计量，它们共享该面板。Stata 的 spec 写作 `(irfname impulse response stat)`，用 `specs=` 传这些三元组，也可用便捷形式。沿用同一道统计量闸门：`var` 之后未定义的那些会报错，而不是画成 0。

**签名**

```python
ws.irf_cgraph(result: 'Any', *, specs: 'Sequence[tuple[str | int, str | int, str | Sequence[str]]] | None' = None, statistic: 'str | Sequence[str]' = 'oirf', impulse: 'str | int | Sequence[str | int] | None' = None, response: 'str | int | Sequence[str | int] | None' = None, periods: 'int' = 10, level: 'float' = 0.95, show_ci: 'bool' = True, lstep: 'int | None' = None, ustep: 'int | None' = None, figsize: 'tuple[float, float] | None' = None, title: 'str | None' = None, grid: 'bool' = True, **plot_kwds: 'Any') -> 'Any'
```

**示例**

```python
fit = ws.VAR(base[["y", "x1"]], lags=1).fit()
ws.irf_cgraph(fit, specs=[('y', 'x1', 'oirf'), ('y', 'x1', 'fevd')], periods=6)
```

**输出**

```text
Figure(1200x360)
```

### `irf_graph`

**Stata 指令:** `irf graph oirf`

画出 Stata `irf graph` 的那张图：每个 (冲击, 响应) 组合一个子图，并带渐近置信带。`statistic=` 选择序列，取 `var` 能提供的五个：`irf`、`oirf`、`cirf`、`coirf`、`fevd`。Stata 语法也接受但在普通 `var` 之后**并未定义**的五个（`dm`、`cdm`、`sirf`、`csirf`、`sfevd`）会报错并说明它们属于哪种模型——因为那些单元格 Stata 打印的是 `.`，画成 0 等于凭空造数。用 `impulse=` 与 `response=`（对应 Stata 的 `impulse()` / `response()`）收窄面板，`show_ci=False` 去掉置信带（Stata 的 `noci`），`level=` 设置信水平（`level(95)` 即 `0.95`），`individual=True` 则每个组合单独一张图。`matplotlib` 为可选依赖，在调用内部导入。可调用为 `ws.irf_graph(fit)`。

**签名**

```python
ws.irf_graph(result: 'Any', *, statistic: 'str' = 'irf', impulse: 'str | int | Sequence[str | int] | None' = None, response: 'str | int | Sequence[str | int] | None' = None, periods: 'int' = 10, level: 'float' = 0.95, lstep: 'int | None' = None, ustep: 'int | None' = None, irf: 'str | Sequence[str] | None' = None, show_ci: 'bool' = True, individual: 'bool' = False, figsize: 'tuple[float, float] | None' = None, same_y: 'bool' = True, title: 'str | None' = None, ax: 'Any' = None, grid: 'bool' = True, save: 'str | None' = None, **plot_kwds: 'Any') -> 'Any'
```

**示例**

```python
fit = ws.VAR(base[['y1','y2']], lags=1).fit()
ws.irf_graph(fit, statistic='oirf', periods=6)
```

**输出**

```text
Figure(1200x720)
```

### `irf_ograph`

**Stata 指令:** `irf ograph`

叠在一张图上的脉冲响应——Stata 的 `irf ograph`，即 `irf graph` 的姊妹命令。`irf graph` 为每个 (冲击, 响应) 组合画一个**子图**，而 `irf ograph` 把多条叠到**同一坐标轴**上，便于直接比较形状。Stata 的 spec 写作 `(irfname impulse response stat)`，用 `ographs=` 传这些三元组即可；也可用便捷形式：给 `impulse=`/`response=` 再给一串 `statistic=`。置信带只在单个 spec 时绘制，因为同一轴上多个重叠区间无法阅读。沿用 `irf_graph` 的同一道统计量闸门：`var` 之后未定义的那些会报错，而不是画成 0。

**签名**

```python
ws.irf_ograph(result: 'Any', *, ographs: 'Sequence[tuple[Any, ...]] | None' = None, statistic: 'str | Sequence[str]' = 'oirf', impulse: 'str | int' = 1, response: 'str | int' = 1, periods: 'int' = 10, level: 'float' = 0.95, show_ci: 'bool' = True, lstep: 'int | None' = None, ustep: 'int | None' = None, figsize: 'tuple[float, float] | None' = None, title: 'str | None' = None, ax: 'Any' = None, grid: 'bool' = True, **plot_kwds: 'Any') -> 'Any'
```

**示例**

```python
fit = ws.VAR(base[["y", "x1"]], lags=1).fit()
ws.irf_ograph(fit, impulse='y', response='x1', statistic=['oirf', 'coirf'], periods=6)
```

**输出**

```text
Figure(700x400)
```

### `irf_series`

**Stata 指令:** `irf table oirf`

`irf_graph` 背后的数值，只是不绘图，也就是 Stata `irf graph <stat>` 所画的序列。接受已拟合的 VAR 或其 `irf()` 分析对象；`statistic=` 取 `var` 能提供的五个（`irf`、`oirf`、`cirf`、`coirf`、`fevd`）；Stata 接受但在 `var` 之后未定义的那些会报错而非返回 0。返回形状为 `(step, response, impulse)` 的 `IrfSeries`。

**签名**

```python
ws.irf_series(result: 'Any', *, statistic: 'str' = 'irf', periods: 'int' = 10, level: 'float' = 0.95, lstep: 'int | None' = None, ustep: 'int | None' = None) -> 'IrfSeries'
```

**示例**

```python
fit = ws.VAR(base[["y", "x1"]], lags=1).fit()
s = ws.irf_series(fit, statistic='oirf', periods=8)
print(s.values.shape)
```

**输出**

```text
None
```

### `irf_store`

**Stata 指令:** `irf set / irf create / irf graph`

把多个命名 IRF 结果集放在一个对象里——即 Stata 的 IRF 文件，由 `irf create` 构建。Stata 为每个 `irf create NAME` 累积一个结果集，直到文件被清空；绘图时遍历每个名字，除非用 `irf()` 收窄。这个类在内存中做同样的事，它存在的理由就是：`irf graph` 为每个 (irfname, impulse, response) 组合画一张子图再合并。

**示例**

```python
import westata as ws
print(type(ws.irf_store).__name__, hasattr(ws.irf_store, 'IrfStore'))
```

**输出**

```text
None
```

### `irf_table`

**Stata 指令:** `irf table irf`

正交化脉冲响应及其 delta 法置信区间——`varbasic` 会登记但不打印它。区间使用 Stata 的`/T` 协方差归一化，数字格式为 Stata 的 `%10.0g`，因此绝对值小于 1e-5 时改用科学计数法。

**签名**

```python
ws.irf_table(fitted: 'IrfResults', *, level: 'float | None' = None, show_ci: 'bool' = True, impulse: 'str | None' = None, response: 'str | None' = None, steps: 'int' = 8, all: 'bool' = False) -> 'IrfTable'
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.varbasic(frame, 'dlny', lags=1, time='t')
print(ws.irf_table(fit))
```

**输出**

```text
None
```

### `ivsvar`

**Stata 指令:** `ivsvar`

工具变量（代理）SVAR。Stata 的语法把**估计器**放在最前——`ivsvar gmm (target = instruments) other_vars, lags(#)`——裸变量列表会被拒绝并报「y1 is not a valid estimator」。它先拟合简化式 VAR（`_ivsvar_gmm.ado:79`）并取其 `e(Sigma)`/`e(b)`（`:92-94`），随后 GMM 阶段解 `:199` 的矩条件，在恰识别下即 `mean(resid_i * instrument_residual)`。本包只实现 `gmm` 估计器与**单个**目标冲击；`mdist` 与多目标冲击会带理由抛错。

**签名**

```python
ws.ivsvar(data: 'pd.DataFrame', target: 'str', instruments: 'str | Sequence[str]', variables: 'Sequence[str] | None' = None, *, lags: 'int' = 1, estimator: 'str' = 'gmm', scale: 'float' = 1.0) -> 'IvSvarResults'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4401)
n = 200
y1 = np.zeros(n)
y2 = np.zeros(n)
proxy = np.zeros(n)
for t in range(1, n):
    shock = rng.normal()
    y1[t] = 0.6 * y1[t - 1] + 0.3 * shock + rng.normal(scale=0.5)
    y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + 0.5 * shock + rng.normal(scale=0.5)
    proxy[t] = shock + rng.normal(scale=0.2)
frame = pd.DataFrame({'y1': y1, 'y2': y2, 'proxy': proxy})
outcome = ws.ivsvar(frame, 'y1', 'proxy', ['y1', 'y2'], lags=1)
print(outcome.target, round(float(outcome.impact[0]), 4))
```

**输出**

```text
None
```

### `kpss`

**Stata 指令:** `kpss varname`

KPSS 平稳性检验——其原假设与旁边的单位根检验**相反**：`H0: 序列（趋势）平稳`。`trend=True` 围绕确定性趋势检验，`False` 围绕常数检验。p 值应读作**反对**平稳性的证据，这一点在紧邻 `dfuller` 使用时容易搞反。

**签名**

```python
ws.kpss(values: 'Any', *, trend: 'bool' = True, maxlag: 'int | None' = None, name: 'str' = '') -> 'KpssResults'
```

**示例**

```python
print(ws.kpss(base['y'].to_numpy()))
```

**输出**

```text
None
```

### `lincom_as_stata`

**Stata 指令:** `lincom`

`result.lincom(expression)` 背后的函数：构造系数的线性组合，给出标准误、检验统计量与置信区间。当表达式在运行时才生成、而非手写时，直接调用它更方便。

**签名**

```python
ws.lincom_as_stata(result: 'Any', expression: 'str', *, level: 'float' = 0.95, eform: 'bool' = False, ratio_label: 'str | None' = None) -> 'Any'
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r = ws.lincom_as_stata(fit, 'x1 + x2')
print(round(r.to_dict()['estimate'], 6))
```

**输出**

```text
None
```

### `lvr2_table`

**Stata 指令:** `lvr2plot`

`lvr2plot`：杠杆值对残差平方，**两者都除以各自的均值**。这个归一化正是让两条参考线落在 1 上的原因——杠杆轴的 `mean(h) = k/N`、残差轴的 `mean(e^2)`。

**签名**

```python
ws.lvr2_table(result: 'Any') -> 'Lvr2Table'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(11)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80)})
table = ws.lvr2_table(ws.Regress.from_formula('y ~ x', frame).fit())
print(round(float(np.mean(table.leverage)), 4))
```

**输出**

```text
None
```

### `pac_table`

**Stata 指令:** `pac`

`pac`：带常数 `1/sqrt(n)` 置信带的偏自相关。`level` 为分数，与本包其他命令一致。

**签名**

```python
ws.pac_table(data: 'Any', *, column: 'str | None' = None, lags: 'int | None' = None, level: 'float' = 0.95) -> 'PacTable'
```

**示例**

```python
import numpy as np, westata as ws
print(round(float(ws.pac_table(np.random.default_rng(4).normal(size=120), lags=3).values[0]), 4))
```

**输出**

```text
None
```

### `panel_describe`

**Stata 指令:** `xtdes`

`panel_describe`：描述面板——实体与时间范围及 `n`/`T`、delta 与 span、各实体观测数的分布，以及观测模式表（`1` 表示该期存在、`.` 表示缺失）。

**签名**

```python
ws.panel_describe(data: 'pd.DataFrame', entity: 'str', time: 'str') -> 'PanelDesResults'
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
ws.panel_describe(panel, entity="pid", time="year")
```

**输出**

```text

     pid:  1, 2, ..., 2                                      n =          2
    year:  1, 2, ..., 2                                      T =          2
           Delta(year) = 1 unit
           Span(year)  = 2 periods
           (pid*year uniquely identifies each observation)

Distribution of T_i:   min      5%     25%       50%       75%     95%     max
                         2       2       2         2         2       2       2

     Freq.  Percent    Cum. |  Pattern
 ---------------------------+---------
        2    100.00  100.00 |  11
 ---------------------------+---------
        2    100.00         |  XX
```

### `panel_description`

**Stata 指令:** `xtset panelvar timevar  /  xtdes  /  xtsum varlist`

面板簿记：`panel_set` 校验实体/时间变量对，`panel_describe` 与 `panel_summarize` 描述面板形态。本模块的每个版式都从 StataNow 19.5 的两个样本逐字符实测得到——一个 48x17 的平衡面板，一个中间有缺口的不平衡面板。

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
ws.panel_describe(panel, entity="pid", time="year")
```

**输出**

```text

     pid:  1, 2, ..., 2                                      n =          2
    year:  1, 2, ..., 2                                      T =          2
           Delta(year) = 1 unit
           Span(year)  = 2 periods
           (pid*year uniquely identifies each observation)

Distribution of T_i:   min      5%     25%       50%       75%     95%     max
                         2       2       2         2         2       2       2

     Freq.  Percent    Cum. |  Pattern
 ---------------------------+---------
        2    100.00  100.00 |  11
 ---------------------------+---------
        2    100.00         |  XX
```

### `panel_overid`

**Stata 指令:** `xtoverid (user-written: Schaffer & Stillman)`

过度识别约束的 Sargan-Hansen 检验，在随机效应面板拟合之后使用——即 Stata 的 `xtreg ..., re` 后接用户自编命令 `panel_overid`（2.1.8，Schaffer & Stillman）。该命令把每个回归元的**组内离差**加入同一方程重新估计，再联合检验这些新增项为零：拒绝意味着随机效应估计量不一致、应改用固定效应。返回 `XtOveridResult`，携带 `statistic`、`df`、`pvalue`，分别对应 Stata 的 `r(j)`、`r(jdf)`、`r(jp)`。参考分布为 `chi2(df)`，`df` 等于斜率个数。两个关键细节：辅助方程用**原始** `e(theta)` 做准去均值（新增列组均值恒为零，重新估计方差成分会使其漂移）；VCE 跟随原拟合的 `e(vcetype)`——同一方程在同方差 VCE 下为 53.285，在 `cov_type="robust"` 下为 221.225。仅实现 `xtreg, re` 分支；`xtreg, fe` 本就由 ado 拒绝，`xtivreg`/`xtivreg2`/`xthtaylor` 分支依赖 `ivreg2` 与本包未记录的工具有集，因此报错而非近似。

**签名**

```python
ws.panel_overid(result: 'Any') -> 'PanelOveridResults'
```

**示例**

```python
fit = ws.PanelRegressRE.from_formula("y ~ x1 + x2", base, entity="firm", time="year").fit()
ws.panel_overid(fit).to_dict()
```

**输出**

```text
{'j': 1.184508111992374, 'jp': 0.5530792071413253, 'jdf': 2.0}
```

### `panel_serial`

**Stata 指令:** `xtserial (user-written, Drukker)`

Wooldridge 的面板数据序列相关检验，即同名用户自编命令 `panel_serial`。它对因变量与**每一个**回归元做一阶差分（无常数项、按面板聚类），再把残差对其自身滞后做同样的回归，最后检验滞后系数是否等于 **-0.5**——因为对 AR(1) 误差差分后系数是 `rho - 1`，无序列相关时正好是 -0.5。`entity` 与 `time` 相当于 `panel_set`。滞后按**(面板, 期)**轴取，因此某个期缺失时缺口两侧的差分都是缺失。第一阶段回归——也就是 Stata 在 `, output` 下打印的那个——**会返回而不是丢弃**，放在 `.first_stage` 上（普通 `StataResults`）；传 `keep_first_stage=False` 可不保留。`lin_1992.dta` 实测：`corr = -0.192578493`、`F = 12.511374217`、`df_r = 27`、`p = 0.001484513`，第一阶段 N = 420、`r2 = 0.5797`、`F = 902.61`，均与 StataNow 19.5 一致。

**签名**

```python
ws.panel_serial(data: 'pd.DataFrame', formula: 'str', *, entity: 'str', time: 'str', keep_first_stage: 'bool' = True) -> 'PanelSerialResults'
```

**示例**

```python
d = base.assign(pid=(np.arange(len(base)) % 12) + 1, period=(np.arange(len(base)) // 12) + 1)
print(ws.panel_serial(d, 'y ~ x1 + x2', entity='pid', time='period'))
```

**输出**

```text
None
```

### `panel_set`

**Stata 指令:** `xtset pid year`

`panel_set`：确认面板结构并给出摘要——平衡性、时间范围与间距。若某个实体的区间内缺期，会追加 `, but with a gap`。列不存在或「实体×时间」无法唯一标识观测时抛出 `ConsistencyError`。

**签名**

```python
ws.panel_set(data: 'pd.DataFrame', entity: 'str', time: 'str') -> 'PanelSetResults'
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
ws.panel_set(panel, entity="pid", time="year")
```

**输出**

```text

Panel variable: pid (strongly balanced)
 Time variable: year, 1 to 2
         Delta: 1 unit
```

### `panel_summarize`

**Stata 指令:** `xtsum y k1`

`panel_summarize`：把每个变量拆成 `overall` / `between` / `within` 三个成分。`within` 标准差是离差的样本标准差（`ddof=1`），`within` 的 `min`/`max` 是离差加回总均值后的值。

**签名**

```python
ws.panel_summarize(data: 'pd.DataFrame', variables: 'Sequence[str]', *, entity: 'str', time: 'str') -> 'PanelSumResults'
```

**示例**

```python
import pandas as pd
panel = pd.DataFrame(
    {"pid": [1, 1, 2, 2], "year": [1, 2, 1, 2], "y": [1.0, 2.0, 3.0, 4.0]}
)
ws.panel_summarize(panel, ["y"], entity="pid", time="year")
```

**输出**

```text

Variable         |      Mean   Std. dev.       Min        Max |    Observations
-----------------+--------------------------------------------+----------------
y        overall |       2.5   1.290994          1          4 |     N =       4
         between |             1.414214        1.5        3.5 |     n =       2
         within  |             .5773503          2          3 |     T =       2
```

### `panel_test0`

**Stata 指令:** `xttest0 (after xtreg, re)`

随机效应的 Breusch-Pagan 拉格朗日乘数检验：面板方差分量是否为零，即检验 `sigma_u = 0`。这是它必须跟在**随机效应**拟合之后的原因——固定效应已经吸收了 `u`，该检验不适用。

**签名**

```python
ws.panel_test0(result: 'Any', *, entity: 'Any' = None) -> 'PanelTest0Results'
```

**示例**

```python
d = base.assign(firm=np.repeat(np.arange(20), 10), t=np.tile(np.arange(10), 20))
f = ws.PanelRegressRE.from_formula('y ~ x1', d, entity='firm', time='t').fit()
print(ws.panel_test0(f, entity=d['firm']))
```

**输出**

```text
None
```

### `plotting`

**Stata 指令:** `(no Stata equivalent -- the figure-building layer)`

为包内每个 `.plot()` 构建图形的唯一位置，使它们都能正确释放图形。它解决的**双图 bug**：在 Jupyter 单元中（包括使用同一 inline 后端的 VS Code）调用 `ws.ac_table(series).plot()` 会显示**两张**图，因为两个独立渲染器都会触发——matplotlib 自己的显示钩子与 inline 后端。从 `Gcf` 注销并重新挂上真实的 canvas 后只剩一张。

**示例**

```python
import westata.plotting as p
print(hasattr(p, 'make_figure'), hasattr(p, 'release'))
```

**输出**

```text
None
```

### `pperron`

**Stata 指令:** `pperron y, trend`

Phillips-Perron 单位根检验，采用 Stata 的拼写。`unitroot` 的薄封装：`pperron(y, trend=True)` 等价于 `unitroot(y, test='pp', regression='ct')`，选项映射与 `dfuller` 相同。返回 `UnitRootResult`；当 `lags=None` 时，Newey-West 滞后截断采用与 `dfuller` 相同的默认值。

**签名**

```python
ws.pperron(endog: 'Any', *, trend: 'bool' = False, lags: 'int | None' = None, autolag: 'str | None' = None, regression: 'str | None' = None) -> 'UnitRootResults'
```

**示例**

```python
ws.pperron(base['y'], trend=True)
```

**输出**

```text

Augmented Dickey–Fuller test for unit root
Variable: y                               Number of obs  = 199
                                          Number of lags =   4

H0: Random walk with or without drift

                                       Dickey–Fuller
                   Test      -------- critical value ---------
              statistic           1%           5%          10%
--------------------------------------------------------------
 Z(t)           -14.483       -4.007       -3.437       -3.137
--------------------------------------------------------------
MacKinnon approximate p-value for Z(t) = 0.0000.
```

### `prais`

**Stata 指令:** `prais depvar indepvars`

Prais-Winsten AR(1) 回归：用估计出的自相关系数变换数据后做 GLS，并迭代到 `rho` 稳定。该变换**保留第一个观测**（这正是 Prais-Winsten 与丢弃首观测的 Cochrane-Orcutt 的区别），因此样本量是完整的。

**签名**

```python
ws.prais(data: 'pd.DataFrame', formula: 'str', *, maxiter: 'int' = 100, tolerance: 'float' = 1e-06, corc: 'bool' = False) -> 'PraisResults'
```

**示例**

```python
print(str(ws.Prais.from_formula('y ~ x1', base).fit())[:180])
```

**输出**

```text
None
```

### `prais_winsten`

**Stata 指令:** `(the estimator behind prais; no separate Stata command)`

作用于裸数组的 Prais-Winsten / Cochrane-Orcutt AR(1) 求解器：返回系数、估计的 rho、迭代次数与 rho 轨迹。`ws.prais` 是它之上的公式级封装。

**签名**

```python
ws.prais_winsten(exog: 'np.ndarray', endog: 'np.ndarray', *, maxiter: 'int' = 100, tolerance: 'float' = 1e-06, rho: 'float | None' = None, corc: 'bool' = False) -> 'tuple[np.ndarray, float, int, list[tuple[int, float]]]'
```

**示例**

```python
coef, rho, iters, trace = ws.prais_winsten(base.x1.to_numpy()[:, None], base.y.to_numpy())
print(round(rho, 6), iters)
```

**输出**

```text
None
```

### `rcm`

**Stata 指令:** `rcm depvar indepvars, trunit(#) trperiod(#)`

单个处理单元的回归控制法：用对照单元的结果变量拟合处理单元的处理前期结果，再对处理后期取平均。`selected=` 直接指定对照单元，选中同一集合时与 Stata 逐位一致。**前向搜索**并非 Stata 所用的同一算法——需要可复现结果请传 `selected=`。

**签名**

```python
ws.rcm(response: 'Any', predictors: 'Any', unit: 'Any', time: 'Any', *, treated_unit: 'Any', treatment_period: 'float', method: 'str' = 'forward', estimate: 'str' = 'ols', criterion: 'str' = 'aicc', selected: 'Sequence[Any] | None' = None, max_predictors: 'int | None' = None, counit: 'Sequence[Any] | None' = None, preperiod: 'Sequence[float] | None' = None, postperiod: 'Sequence[float] | None' = None) -> 'RcmResults'
```

**示例**

```python
d = base.assign(unit=np.repeat(np.arange(20), 10), t=np.tile(np.arange(10), 20))
r = ws.rcm(d['y'], d[['x1']], d['unit'], d['t'], treated_unit=0, treatment_period=6, selected=[1, 2])
round(r.att, 6)
```

**输出**

```text
-1.192987
```

**注意:** 自动模型搜索**未**与 Stata 对齐。Stata 自身的选择在前期拟合上远差于穷举最优，因为它的回归设定与这里任何重建都不同；有一条测试显式断言这一不匹配，避免两条路径被误认为等价。

### `rd_fuzzy`

**Stata 指令:** `rdrobust ..., fuzzy()`

模糊断点回归：在**单一**带宽下两次锐断点拟合的 Wald 比值。实测（StataNow 19.5，500 个观测，不完全依从，cutoff 0）：第一阶段在带宽 `.206` 下给 `.82621`，模糊估计量为 `.78915`，两者之比就是报告的 `tau`。

**签名**

```python
ws.rd_fuzzy(response: 'Any', running: 'Any', treatment: 'Any', *, cutoff: 'float' = 0.0, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None, order: 'int' = 1, bias_order: 'int' = 0, kernel: 'str' = 'triangular', covs: 'Any' = None, weights: 'Any' = None, level: 'float | None' = None) -> "'RDFuzzyResults'"
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(4402)
n = 300
running = rng.uniform(-1, 1, size=n)
treatment = (running > 0) * 0.85 + rng.uniform(0, 0.3, size=n)
y = 0.6 * (treatment > 0.5) + rng.normal(scale=0.3, size=n)
frame = pd.DataFrame({'y': y, 'run': running, 'treat': treatment})
print(round(float(ws.RDFuzzy.from_variables('y', 'run', 'treat', frame, cutoff=0.0).fit().tau), 4))
```

**输出**

```text
None
```

### `rdbwdensity`

**Stata 指令:** `rdbwselect y x, c(0)`

:class:`RDBWSelect` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdbwdensity(running, *, cutoff: 'float' = 0.0, order: 'int' = 2, fitselect: 'str' = 'unrestricted', kernel: 'str' = 'triangular', vce: 'str' = 'jackknife', masspoints: 'bool' = True, regularize: 'bool' = True, nlocalmin: 'int' = -1, nuniquemin: 'int' = -1, bwselect: 'str' = 'comb') -> 'dict'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(3)
x = rng.uniform(-1, 1, size=800)
y = 0.8 * (x > 0) + 0.3 * x + rng.normal(scale=0.3, size=800)
result = ws.rdbwselect(y, x, cutoff=0.0, order=1, bwselect='mserd')
print(round(result.h['mserd'][0], 4), round(result.b['mserd'][0], 4))
```

**输出**

```text
None
```

### `rdbwselect`

**Stata 指令:** `rdbwselect y x, c(0)`

:class:`RDBWSelect` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdbwselect(response, running, *, cutoff: 'float' = 0.0, order: 'int' = 1, bias_order: 'int' = 0, deriv: 'int' = 0, kernel: 'str' = 'triangular', bwselect: 'str' = 'mserd', scaleregul: 'float' = 1.0, matches: 'int' = 3, stdvars: 'bool' = True, covs=None, covs_drop: 'str' = 'pinv', precision: 'str' = 'double', fuzzy=None, weights=None, all_selectors: 'bool' = False, bwrestrict: 'bool' = True, masspoints: 'str' = 'adjust') -> 'RDBWSelectResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(3)
x = rng.uniform(-1, 1, size=800)
y = 0.8 * (x > 0) + 0.3 * x + rng.normal(scale=0.3, size=800)
result = ws.rdbwselect(y, x, cutoff=0.0, order=1, bwselect='mserd')
print(round(result.h['mserd'][0], 4), round(result.b['mserd'][0], 4))
```

**输出**

```text
None
```

### `rddensity`

**Stata 指令:** `rddensity x, c(0)`

:class:`RDDensity` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rddensity(running, *, cutoff: 'float' = 0.0, order: 'int' = 2, fitselect: 'str' = 'unrestricted', kernel: 'str' = 'triangular', bandwidth: 'float | tuple[float, float] | None' = None, test_order: 'int | None' = None, vce: 'str' = 'jackknife', bwselect: 'str' = 'comb', masspoints: 'bool' = True, regularize: 'bool' = True, nlocalmin: 'int' = -1, nuniquemin: 'int' = -1, plot: 'bool' = False, plot_range: 'tuple[float, float] | None' = None, plot_n: 'tuple[int, int]' = (10, 10), plot_grid: 'str' = 'es', histogram: 'bool' = True, hist_range: 'tuple[float, float] | None' = None, hist_n: 'tuple[int, int] | None' = None, hist_width: 'tuple[float, float] | None' = None, hide: 'bool' = False, running_name: 'str' = '', show_all: 'bool' = False, binomial: 'bool' = True, binom_n: 'int' = 0, binom_nstep: 'int' = 0, binom_w: 'float | tuple[float, float] | None' = None, binom_wstep: 'float | tuple[float, float] | None' = None, binom_nw: 'int' = 10, binom_p: 'float' = 0.5, level: 'float' = 0.95) -> 'RDDensityResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(5)
x = rng.uniform(-1, 1, size=1000)
result = ws.rddensity(x, cutoff=0.0)
print(round(result.pvalue, 4))
```

**输出**

```text
None
```

### `rdmc`

**Stata 指令:** `rdmc y x, cvar(cvar)`

:class:`RDMC` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdmc(response, running, cutoff_variable, *, order: 'int' = 1, kernel: 'str' = 'triangular', level: 'float' = 0.95, conventional: 'bool' = False, bandwidth: 'float | list[float] | None' = None, bias_bandwidth: 'float | list[float] | None' = None) -> 'RDMCResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(9)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 0.7 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdmc(y, x, cv)
print(round(float(result.tau_bc), 4) if hasattr(result, 'tau_bc') else 'ok')
```

**输出**

```text
None
```

### `rdmcplot`

**Stata 指令:** `rdmcplot y x, cvar(cvar)`

:class:`RDMCPlot` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdmcplot(response, running, cutoff_variable, *, order: 'int' = 1, binselect: 'str' = 'esmv', bins: 'int | None' = None, ci: 'float | None' = None, shade: 'bool' = False, nobins: 'bool' = False, nopoly: 'bool' = False, noscatter: 'bool' = False, noxline: 'bool' = False, nodraw: 'bool' = False, hide: 'bool' = False, plot: 'bool' = True) -> 'RDMCPlotResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(7)
cv = rng.choice([-0.5, 0.0, 0.5], size=600)
x = cv + rng.uniform(-0.4, 0.4, size=600)
y = 1.0 + 2.0 * (x - cv) + rng.normal(0, 0.3, size=600)
result = ws.rdmcplot(y, x, cv, order=2, plot=False)
print([round(c, 2) for c in result.cutoffs])
```

**输出**

```text
None
```

### `rdms`

**Stata 指令:** `rdms y x, cvar(cvar)`

:class:`RDMS` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdms(response, running, cutoff_variable, *, order: 'int' = 1, kernel: 'str' = 'triangular', conventional: 'bool' = False, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None) -> 'RDMSResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(13)
x = rng.uniform(-1, 1, size=600)
cv = rng.choice([-0.3, 0.3], size=600)
y = 0.6 * (x > cv) + rng.normal(scale=0.3, size=600)
result = ws.rdms(y, x, cv)
print(type(result).__name__)
```

**输出**

```text
None
```

### `rdplot`

**Stata 指令:** `rdplot y x, c(0)`

:class:`RDPlot` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdplot(response, running, *, cutoff: 'float' = 0.0, order: 'int' = 4, bins: 'int | tuple[int, int] | None' = None, binselect: 'str' = 'esmv', scale: 'float | tuple[float, float] | None' = None, support: 'tuple[float, float] | None' = None, kernel: 'str' = 'uniform', ci: 'float | None' = None, covs=None, covs_eval: 'str' = 'mean', covs_drop: 'str' = 'pinv', weights=None, hide: 'bool' = False, shade: 'bool' = False, plot: 'bool' = True, outcome_name: 'str' = '', running_name: 'str' = '') -> 'RDPlotResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(11)
x = rng.uniform(-1, 1, size=400)
y = 0.9 * (x > 0) + 0.4 * x + rng.normal(scale=0.25, size=400)
result = ws.rdplot(y, x, cutoff=0.0, order=4, ci=95, plot=False)
print(result.bins_left, result.bins_right)
```

**输出**

```text
None
```

### `rdrandinf`

**Stata 指令:** `rdrandinf y x, wl(-0.5) wr(0.5)`

:class:`RDRandInfResults` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdrandinf(response, running, *, cutoff: 'float' = 0.0, window: 'tuple[float, float] | None' = None, order: 'int' = 0, kernel: 'str' = 'uniform', reps: 'int' = 1000, statistic: 'str' = 'diffmeans', nulltau: 'float' = 0.0, bernoulli: 'float | None' = None, evall: 'float | None' = None, evalr: 'float | None' = None, covariates=None, interfci: 'float' = 0.0, wasymmetric: 'bool' = False, nwindows: 'int' = 10, dropmissing: 'bool' = False, approximate: 'bool' = False, firststage=None, fuzzy=None, seed: 'int | None' = None) -> 'RDRandInfResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(6)
x = rng.uniform(-1, 1, size=300)
y = 0.8 * (x > 0) + rng.normal(scale=0.4, size=300)
result = ws.rdrandinf(y, x, window=(-0.5, 0.5), reps=100, seed=1)
print(type(result).__name__)
```

**输出**

```text
None
```

### `rdrbounds`

**Stata 指令:** `rdrbounds x, wlist(0.1 0.2) gammalist(0.5 1 1.5)`

:class:`RDRBoundsResults` 的函数形式，返回同样的结果对象。

**签名**

```python
ws.rdrbounds(response, running, *, cutoff: 'float' = 0.0, window: 'float | None' = None, gammas=None, statistic: 'str' = 'ranksum', reps: 'int' = 500, order: 'int' = 0, nulltau: 'float' = 0.0, seed: 'int | None' = None, fmpval: 'bool' = False, bound: 'str | None' = None, expgamma=None, evalat: 'str | None' = None, prob=None) -> 'RDRBoundsResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(4)
y = np.concatenate([rng.normal(0, 1, 200), rng.normal(0.5, 1, 200)])
x = np.concatenate([rng.uniform(-1, 0, 200), rng.uniform(0, 1, 200)])
result = ws.rdrbounds(y, x, window=[0.5, 0.8], gammas=[1.0, 1.5], reps=50)
print(result.windows)
```

**输出**

```text
None
```

### `rdrobust`

**Stata 指令:** `rdrobust depvar runvar, c(#)`

尖锐断点回归估计：切点两侧各做一个局部多项式拟合，在切点处相减。**点估计精确**（在真实数据上验证到九位有效数字）。必须显式给出 `bandwidth`——Stata 的 MSE 最优带宽选择器未实现，所以 `None` 会报错而不是静默选一个。

**签名**

```python
ws.rdrobust(response: 'Any', running: 'Any', *, cutoff: 'float' = 0.0, bandwidth: 'float | None' = None, bias_bandwidth: 'float | None' = None, order: 'int' = 1, bias_order: 'int' = 0, kernel: 'str' = 'triangular', covs: 'Any' = None, weights: 'Any' = None, level: 'float | None' = None, scalepar: 'float' = 1.0) -> 'RDRobustResults'
```

**示例**

```python
x = base['x1'].to_numpy()
y = 2.0 * (x > 0) + 0.5 * x + base['x2'].to_numpy() * 0.1
round(ws.rd_robust(y, x, cutoff=0.0, bandwidth=0.8).tau, 4)
```

**输出**

```text
1.9415
```

**注意:** 未复现稳健（CCT）标准误：`rdrobust_vce` 只存在于编译后的 lrdrobust.mlib 中，因此 se/z/ci 为 NaN。其外围的组装步骤已用 Stata 自身的 e(V_cl_l)/e(V_cl_r) 验证过。

### `rdsensitivity`

**Stata 指令:** `rdsensitivity y x, wlist(0.05 0.1 0.15) reps(200)`

:class:`RDSensitivityResults` 的函数形式，返回同样的结果对象。窗口与效应量上的 p 值网格；`pvalues[window][effect]` 是 Stata `r(results)`（`effects x windows`）的转置。这些 p 值是置换估计，单次 Stata 运行只是随机抽样：`reps(200)` 时在 p≈0.5 附近标准误可达 0.035。

**签名**

```python
ws.rdsensitivity(response, running, *, cutoff: 'float' = 0.0, windows=None, effects=None, order: 'int' = 0, kernel: 'str' = 'uniform', reps: 'int' = 1000, ci_level: 'float' = 0.95, evalat: 'str' = 'cutoff', statistic: 'str' = 'diffmeans', vce: 'str | None' = None, ci_alpha: 'float | None' = None, seed: 'int | None' = None) -> 'RDSensitivityResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(8)
x = rng.uniform(-1, 1, size=300)
y = 0.5 * (x > 0) + rng.normal(scale=0.5, size=300)
result = ws.rdsensitivity(y, x, windows=[0.3, 0.5], reps=100, seed=1)
print(type(result).__name__)
```

**输出**

```text
None
```

### `rdwinselect`

**Stata 指令:** `rdwinselect y x, c(0) reps(200) seed(4)`

:class:`RDWinSelectResults` 的函数形式，返回同样的结果对象。**参数顺序很关键**：`rdwinselect.ado` 第 12 行声明的是 `syntax varlist (min=1)`，所以 `rdwinselect y x` 里第一个变量是运行变量，其后全部是协变量。窗口遍历是对 `rdlocrand_findwobs_sym` 的精确移植，包括朴素重构容易漏掉的两点：位置按整个质量点块前进，以及一旦两侧都不再能各放下 `wobs` 个观测就停止 —— 这就是 Stata 有时打印的窗口数少于 `nwindows` 的原因。

**签名**

```python
ws.rdwinselect(running, *, covariates=None, cutoff: 'float' = 0.0, obsmin: 'int' = 10, obsstep: 'int' = 5, windows: 'int' = 10, level: 'float' = 0.15, reps: 'int' = 1000, statistic: 'str' = 'diffmeans', wasymmetric: 'bool' = False, wmasspoints: 'bool' = False, nwindows: 'int' = 10, dropmissing: 'bool' = False, order: 'int' = 0, approximate: 'bool' = False, seed: 'int | None' = None) -> 'RDWinSelectResults'
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(2)
running = rng.uniform(-1, 1, size=400)
covariate = running ** 2 + rng.normal(scale=0.1, size=400)
result = ws.rdwinselect(running, covariates=covariate.reshape(-1, 1), reps=100, seed=4)
print(len(result.windows), result.recommended)
```

**输出**

```text
None
```

### `relabel_cov_type`

**Stata 指令:** `(no Stata equivalent -- an internal bookkeeping method)`

在协方差矩阵被替换后，记录实际使用的协方差类型。`Areg` 先用占位矩阵拟合、再在完整设计上重建真正的 HC2/HC3，因此在此处重贴标签；读 `result.cov_type` 的调用者必须看到实际计算的那个，而不是占位值。

**签名**

```python
ws.relabel_cov_type(self, cov_type: 'str') -> 'None'
```

**示例**

```python
from westata.protocols import SSC
fit = ws.Regress.from_formula('y ~ x1', base).fit(cov_type='HC1')
print(fit.cov_type)
```

**输出**

```text
None
```

### `render_estimates_table`

**Stata 指令:** `estimates table m1 m2 ..., b se`

把任意多个已拟合模型并排，采用 Stata `estimates table` 的布局——它与 `esttab` 是不同的形态：没有列号、没有依赖变量行，末尾以 `Legend: b/se` 收尾。每个模型一列，系数一行、标准误在下一行。

**签名**

```python
ws.render_estimates_table(results: 'Sequence[Any]', *, model_names: 'Sequence[str] | None' = None, se: 'bool' = True, star: 'Sequence[float] | None' = None, mtitle: 'bool' = False, stats: 'Sequence[str] | None' = None, pvalues: 'bool' = False) -> 'str'
```

**示例**

```python
ws.render_estimates_table([ws.Regress.from_formula('y ~ x1', base).fit(), ws.Regress.from_formula('y ~ x1 + x2', base).fit()], model_names=['a', 'b'])
```

**输出**

```text

----------------------------------------
    Variable |     a            b       
-------------+--------------------------
          x1 |  .84252495    .84064454  
             |  .08042338    .07247108  
          x2 |              -.51208701  
             |                .0748223  
       _cons |  .97235675    1.0050025  
             |  .08242638    .07442849  
----------------------------------------
                            Legend: b/se
```

**注意:** 几何是推导出来的：14 字符标签槽，之后每个模型 13 列，规则线为 14 + 13*n 个字符、'+' 位于索引 13。名称居中，超过十个字符则缩写。数值在 |v|≥1 时用八位有效数字，否则八位小数。注意 VCE 约定：Stata 的 `regress, r` 是 HC1，`ivregress ..., r` 是 HC0；混合 OLS 与 IV 的表格需要对 OLS 用 cov_type='HC1'、对 IV 用 'HC0'。

### `render_esttab`

**Stata 指令:** `esttab m1 m2, se r2 mtitle`

把一个或多个已拟合结果渲染为 Stata `esttab` 打印的**文本**：`(1) (2)` 编号行、给出 `model_names` 时的 `mtitle` 行、带括号内标准误与显著性星号的系数行，以及统计量页脚。`stats` 是 `(标签, 来源)` 对序列，默认给出来自 `nobs` 的 `N`；`stats_digits` 控制页脚小数位。与返回数据框给程序用的 `etable` 不同，本函数返回可打印字符串。实测的 44 列版式最多容纳两个模型。

**签名**

```python
ws.render_esttab(results: 'Sequence[Any]', *, model_names: 'Sequence[str] | None', digits: 'int' = 3, se: 'bool' = True, stars: 'bool' = True, stats: 'Sequence[tuple[str, Any]] | None' = None, stats_digits: 'int' = 3) -> 'str'
```

**示例**

```python
m1 = ws.Regress.from_formula('y ~ x1', base).fit()
m2 = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
ws.render_esttab([m1, m2], model_names=['m1', 'm2'], stats=[('N', 'nobs'), ('R-sq', 'r2')])
```

**输出**

```text

--------------------------------------------
                      (1)             (2)   
                       m1              m2   
                        y               y   
--------------------------------------------
x1                  0.843***        0.841***
                 (0.0804)        (0.0725)   

x2                                 -0.512***
                                 (0.0748)   

_cons               0.972***        1.005***
                 (0.0824)        (0.0744)   
--------------------------------------------
N                     200             200   
R-sq                0.357           0.480   
--------------------------------------------
Standard errors in parentheses
* p<0.05, ** p<0.01, *** p<0.001
```

### `rvf_table`

**Stata 指令:** `rvfplot`

`rvfplot`：残差对拟合值。漏斗形表示异方差；弯曲表示均值函数设定有误。参考线位于 `reference`，默认为零。

**签名**

```python
ws.rvf_table(result: 'Any') -> 'RvfTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(9)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80)})
print(len(ws.rvf_table(ws.Regress.from_formula('y ~ x', frame).fit()).fitted))
```

**输出**

```text
None
```

### `rvp_table`

**Stata 指令:** `rvpplot`

`rvpplot predictor`：残差对该预测变量自身取值作图，显示线性项漏掉的形状，而不是整体拟合情况。

**签名**

```python
ws.rvp_table(result: 'Any', predictor: 'str') -> 'RvpTable'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(10)
frame = pd.DataFrame({'y': rng.normal(size=80), 'x': rng.normal(size=80)})
fitted = ws.Regress.from_formula('y ~ x', frame).fit()
print(ws.rvp_table(fitted, 'x').predictor)
```

**输出**

```text
None
```

### `summarize`

**Stata 指令:** `summarize varlist`

Stata 原生 `summarize` 表：每个变量的非缺失数、均值、标准差、最小值与最大值，一行 71 个字符。这是**六列**形式；`estat_summarize` 是估计样本变体（无 Obs 列、表头不同），两者不能互相替代。数值按 `%9.0g` 打印，所以同一列中 `106.2666` 与 `29.61636` 的小数位不同。`weights` 切换为频数权重，此时 Obs 单元格按 Stata 的做法报告权重和。

**签名**

```python
ws.summarize(data: 'Any', variables: 'Sequence[str] | None' = None, *, weights: 'Any' = None, detail: 'bool' = False) -> 'Any'
```

**示例**

```python
ws.summarize(base, ['y', 'x1'])
```

**输出**

```text

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
           y |        200    1.020667    1.447346  -2.752204   4.881985
          x1 |        200    .0573402    1.025868  -2.832134   3.278208
```

### `supported_types`

**Stata 指令:** `(the predict type list a model accepts)`

给定模型支持的 `predict` 类型元组，如 `supported_types('regress')`。请求列表之外的类型会报错，而不是静默返回另一个量。

**签名**

```python
ws.supported_types(model_name: 'str') -> 'tuple[str, ...]'
```

**示例**

```python
print(ws.supported_types('regress'))
```

**输出**

```text
None
```

### `synth`

**Stata 指令:** `synth y x1 x2, trunit(1) trperiod(2005)`

合成控制估计（Stata `synth`，默认基于回归的 V 路径）。用若干控制单元构造加权组合，使其在干预前的预测变量均值上与处理单元匹配，再以之作为反事实。`unit`/`time`/`depvar` 指定面板列，`predictors` 为匹配变量，`trunit`/`trperiod` 为处理单元与干预时点。返回冻结的 `SynthResult` 数据类；由于 `synth` 没有系数向量、没有 `e(V)`、也没有自由度，这些 statsmodels 风格属性被刻意省略而不伪造。示例内联构造一个 5 单元 x 9 期的小平衡面板，因此不依赖任何外部 .dta 文件。

**签名**

```python
ws.synth(data: 'Any', *, unit: 'str', time: 'str', depvar: 'str', predictors: 'Sequence[str]', trunit: 'Any', trperiod: 'float', counit: 'Sequence[Any] | None' = None, xperiod: 'Sequence[float] | None' = None, mspeperiod: 'Sequence[float] | None' = None, resultsperiod: 'Sequence[float] | None' = None, customV: 'Sequence[float] | None' = None, unitnames: 'str | None' = None, margin: 'float' = 0.005, maxiter: 'int' = 1000, sigf: 'int' = 12, bound: 'float' = 10, nested: 'bool' = False, allopt: 'bool' = False, technique: 'str | None' = None, iterate: 'int | None' = None, nrtolerance: 'float | None' = None, nonrtolerance: 'bool' = False, difficult: 'bool' = False, search: 'str | None' = None, trace: 'bool' = False, keep: 'str | None' = None, replace: 'bool' = False, figure: 'bool' = False, placebo: 'bool' = False, **unsupported: 'Any') -> 'SynthResults'
```

**示例**

```python
units = [1, 2, 3, 4, 5]
years = np.arange(1997, 2006)
u = np.repeat(units, len(years))
t = np.tile(years, len(units))
rng = np.random.default_rng(0)
x1 = 0.5 * u + rng.normal(size=len(u))
x2 = 0.2 * u + rng.normal(size=len(u))
y = 1.0 + 0.8 * x1 - 0.4 * x2 + 0.1 * (t - 1997) + 5.0 * (u == 1) * (t >= 2005) + rng.normal(size=len(u))
panel = pd.DataFrame({'unit': u, 'year': t, 'x1': x1, 'x2': x2, 'y': y})
ws.Synth.from_variables(panel, unit='unit', time='year', depvar='y', predictors=['x1', 'x2'], trunit=1, trperiod=2005).fit().RMSPE
```

**输出**

```text
1.3651043054505119
```

**注意:** 仅实现默认路径：`nested`/`allopt`、`figure`、`keep()`、`placebo` 以及任何推断量都会抛出 `UnsupportedError`。`customV` 提供对角预测变量权重；`xperiod`/`mspeperiod`/`resultsperiod` 覆盖预处理窗口。输出的 `W_weights` 按 Stata 做法四舍五入到 3 位小数，而 `RMSPE` 使用精确 QP 权重。

### `synth2`

**Stata 指令:** `synth2 y x1 x2, trunit(1) trperiod(2005)`

Stata `synth2` 的非图形功能实现。`synth2` 是包装器：全部优化委托给 `ws.synth`，自身增加拟合统计量（`rmse`/`r2`/`att`）、6 列协变量平衡表（`bal`）、非零单位权重（`U_wt`）、V 对角矩阵（`V_wt`）、空间安慰剂（假处理单位 -> `mspe` + 逐期双侧/右侧/左侧 p 值 `pval`，可选 `cut()`）、时间安慰剂（`placebo('period(2001)')`，仅重估、无推断）以及留一法逐期 min/max 包络（`loo=True`）。选项与 Stata 对应：`counit`、`preperiod`、`postperiod`、`xperiod`、`mspeperiod`、`customV`、`nested`、`allopt` 及四个优化器参数。返回冻结的 `Synth2Result`。纯图形选项（`figure`/`nofigure`/`savegraph`/`show`）与 Stata `frame()`/`symbol()` 明确拒绝/不实现，全部结果由结果对象属性承载。证据等级按量定为 E2：公式层（bal/U_wt/V_wt）达机器精度，重跑链路继承 `ws.synth` 秩亏 QP 的差异。

**签名**

```python
ws.synth2(data: 'Any', *, unit: 'str', time: 'str', depvar: 'str', predictors: 'Sequence[str]', trunit: 'Any', trperiod: 'float', counit: 'Sequence[Any] | None' = None, ctrlunit: 'Sequence[Any] | None' = None, preperiod: 'Sequence[float] | None' = None, postperiod: 'Sequence[float] | None' = None, xperiod: 'Sequence[float] | None' = None, mspeperiod: 'Sequence[float] | None' = None, customV: 'Sequence[float] | None' = None, nested: 'bool' = False, allopt: 'bool' = False, margin: 'float' = 0.005, maxiter: 'int' = 1000, sigf: 'int' = 12, bound: 'float' = 10, placebo: 'str | None' = None, loo: 'bool' = False, figure: 'bool' = False, nofigure: 'bool' = False, savegraph: 'str | None' = None, symbol: 'int' = 1, frame: 'str | None' = None, show: 'int | None' = None, **unsupported: 'Any') -> 'Synth2Results'
```

**示例**

```python
units = [1, 2, 3, 4, 5]
years = np.arange(1997, 2006)
u = np.repeat(units, len(years))
t = np.tile(years, len(units))
rng = np.random.default_rng(0)
x1 = 0.5 * u + rng.normal(size=len(u))
x2 = 0.2 * u + rng.normal(size=len(u))
y = 1.0 + 0.8 * x1 - 0.4 * x2 + 0.1 * (t - 1997) + 5.0 * (u == 1) * (t >= 2005) + rng.normal(size=len(u))
panel = pd.DataFrame({'unit': u, 'year': t, 'x1': x1, 'x2': x2, 'y': y})
ws.Synth2.from_variables(panel, unit='unit', time='year', depvar='y', predictors=['x1', 'x2'], trunit=1, trperiod=2005).fit().rmse
```

**输出**

```text
1.3651043054505119
```

**注意:** `synth2.ado:330` 用 `ereturn clear` 清空 `synth` 的 e()，Python 结果面是 synth2 自己的，另附 `synth_result` 保留原始拟合。`R2` 分母是合成值的处理前离差（ado:647，非标准）。聚合概率与逐期 p 值把处理组自身计入分母且用 >= 比较（ado:441/940/947-949）。时间安慰剂不产生 mspe/pval。`frame()`/`symbol()` 是 Stata 特有的结果数据集机制，由 Synth2Result 属性替代。

### `tebalance_box`

**Stata 指令:** `tebalance box`

平衡性箱线图：匹配前后每个协变量的标准化差异。`plot=False` 时只返回表，不画图。

**签名**

```python
ws.tebalance_box(treatment: 'Any', covariates: 'Any' = None, *, match_weights: 'Any' = None, names: 'Sequence[str] | None' = None, variable: 'Any' = None, title: 'str | None' = None, plot: 'bool' = True)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(1)
n = 300
z = rng.normal(size=(n, 2))
t = (rng.uniform(size=n) < 1 / (1 + np.exp(-z[:, 0]))).astype(float)
y = 1.0 + t + z[:, 0] + rng.normal(size=n)
result = ws.teffects_psmatch(y, t, z, estimand='atet', generate='match')
print(type(ws.tebalance_box(result, covariates=z, plot=False)).__name__)
```

**输出**

```text
None
```

### `tebalance_density`

**Stata 指令:** `tebalance density`

平衡性密度图：匹配前后两侧的倾向得分分布。`plot=False` 时返回分箱数据而不画图。

**签名**

```python
ws.tebalance_density(treatment: 'Any', covariates: 'Any' = None, *, match_weights: 'Any' = None, names: 'Sequence[str] | None' = None, variable: 'Any' = None, title: 'str | None' = None, plot: 'bool' = True)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(1)
n = 300
z = rng.normal(size=(n, 2))
t = (rng.uniform(size=n) < 1 / (1 + np.exp(-z[:, 0]))).astype(float)
y = 1.0 + t + z[:, 0] + rng.normal(size=n)
result = ws.teffects_psmatch(y, t, z, estimand='atet', generate='match')
print(type(ws.tebalance_density(result, covariates=z, plot=False)).__name__)
```

**输出**

```text
None
```

### `teoverlap`

**Stata 指令:** `teffects overlap`

倾向得分重叠图 `OverlapTable`：处理组与对照组的得分密度，用于判断两组是否有共同支撑。

**签名**

```python
ws.teoverlap(propensity_score: 'Any', treatment: 'Any', *, ptlevel: 'Any' = 1, control: 'Any' = None, title: 'str | None' = None, plot: 'bool' = True)
```

**示例**

```python
import numpy as np, westata as ws
rng = np.random.default_rng(1)
n = 300
z = rng.normal(size=n)
treatment = (rng.uniform(size=n) < 1 / (1 + np.exp(-z))).astype(float)
score = 1 / (1 + np.exp(-z))
print(type(ws.teoverlap(score, treatment, plot=False)).__name__)
```

**输出**

```text
None
```

### `test_as_stata`

**Stata 指令:** `test`

`result.test(...)` 背后的函数：跑一条或多条 Wald 约束，返回 Stata `test` 的输出。每个参数是一条约束规格；单个字符串里的逗号不是分隔符。

**签名**

```python
ws.test_as_stata(result: 'Any', *specs: 'Any', coef: 'bool' = False, mtest: 'str | None' = None, df: 'int | None' = None) -> 'WaldTest | dict[str, Any]'
```

**示例**

```python
fit = ws.Regress.from_formula('y ~ x1 + x2', base).fit()
r = ws.test_as_stata(fit, 'x1', 'x2')
print(r)
```

**输出**

```text
None
```

### `treatment_balance_summarize`

**Stata 指令:** `tebalance summarize`

匹配后的协变量平衡性：每个变量的标准化差与方差比（原始与匹配后），以及四个观测计数。公式取自 `_tebalance_summarize.ado`：标准化差为 `(m1 - m0) / sqrt((v1 + v0)/2)`，方差比为 `v1 / v0`，匹配列用匹配权重重新加权对照组。把处理/对照权重作为 `match_weights` 传入。

**签名**

```python
ws.treatment_balance_summarize(treatment: 'Any', covariates: 'Any' = None, *, match_weights: 'Any' = None, names: 'list[str] | None' = None, exact: 'tuple[str, ...]' = (), normalize_counts: 'bool' = False) -> 'BalanceSummary'
```

**示例**

```python
ps = np.asarray(ws.Logit.from_formula('treat ~ x1 + x2', base).fit().predict())
c = np.flatnonzero(base['treat'].to_numpy() == 0)
w = np.zeros(len(base))
[w.__setitem__(c[np.abs(ps[i] - ps[c]).argmin()], 1.0) for i in np.flatnonzero(base['treat'].to_numpy() == 1)]
ws.treatment_balance_summarize(base['treat'].to_numpy(), base[['x1','x2']].to_numpy(), match_weights=w, names=['x1','x2'])
```

**输出**

```text
Covariate balance summary

                         Raw      Matched
-----------------------------------------
Number of obs =          200          179
Treated obs   =          128          128
Control obs   =           72           51
-----------------------------------------

-----------------------------------------------------------------
                |Standardized differences          Variance ratio
                |        Raw     Matched           Raw    Matched
----------------+------------------------------------------------
             x1 |  -.1960176   -.0278721      1.036638   1.192021
             x2 |  -.3042354   -.2882414      .7707397   .8606013
-----------------------------------------------------------------
```

**注意:** 在参考的 nsw_dw 拟合上，八个协变量中有七个与 Stata 逐位一致；第八个（`age`）因并列权重的分配方式略有不同而有残差，该差异被记录而非隐藏。

### `treatment_effects_nnmatch`

**Stata 指令:** `teffects nnmatch ..., atet`

在马氏距离（Stata 默认度量，`e(metric)` 为 "mahalanobis"）上做最近邻匹配的 ATET，使用样本协方差矩阵的逆。并列规则与 `treatment_effects_psmatch` 相同：第 k 小距离上的所有对照都被使用并取平均。`caliper` 限定最大距离；处理组个体若在 caliper 内没有对照则报错，而不是借用远处的对照，这正是 Stata 的 "no matches" 情形。

**签名**

```python
ws.treatment_effects_nnmatch(response: 'Any', treatment: 'Any', covariates: 'Any', *, nneighbor: 'int' = 1, caliper: 'float | None' = None, tie_tolerance: 'float' = 1e-10, estimand: 'str' = 'ate') -> 'NnmatchResults'
```

**示例**

```python
ws.treatment_effects_nnmatch(base['ytreat'], base['treat'], base[['x1','x2','x3']].to_numpy(), nneighbor=4)
```

**输出**

```text
NnmatchResults(ate=1.4320757459831308, nobs=200, treated=128, controls=72, nneighbor=4, matches_min=4, matches_max=4, metric='mahalanobis', caliper=inf, atet=1.4150728330730742, estimand='ate', se=0.17597381800671766, z=8.138004631623453, pvalue=4.0184547570596557e-16, ci_lower=1.0871734004679583, ci_upper=1.7769780914983033)
```

### `treatment_effects_psmatch`

**Stata 指令:** `teffects psmatch ..., atet`

`treatment_effects_psmatch` 做倾向得分最近邻匹配的 ATET。倾向得分来自处理变量对协变量的 logit（Stata 默认的处理模型）。并列（ties）是关键：第 k 小距离上的**所有**对照都算匹配，而不只取一个，这正是与 Stata 吻合的原因。参考数据上 `nneighbor=1` 的并列数可达 8、`nneighbor=4` 可达 11，这些计数会一并报告。

**签名**

```python
ws.treatment_effects_psmatch(response: 'Any', treatment: 'Any', covariates: 'Any', *, nneighbor: 'int' = 1, tie_tolerance: 'float' = 1e-09, outcome: 'str' = '', caliper: 'float | None' = None, estimand: 'str' = 'ate', psm_adjustment: 'bool' = True, level: 'float' = 0.95, noci: 'bool' = False, nopvalues: 'bool' = False, control: 'Any' = None, tlevel: 'Any' = None, pstolerance: 'float' = 1e-05, generate: 'str | None' = None, fweights: 'Any' = None, tmodel: 'str' = 'logit', nn_variance: 'int' = 2, variance: 'bool' = True, hetprobit_covariates: 'Any' = None, vce: 'str' = 'robust', covariate_names: 'Any' = None) -> 'PsmatchResults'
```

**示例**

```python
ws.treatment_effects_psmatch(base['ytreat'], base['treat'], base[['x1','x2','x3']].to_numpy(), nneighbor=1)
```

**输出**

```text

Treatment-effects estimation                   Number of obs      =        200
Estimator      : propensity-score matching     Matches: requested =          1
Outcome model  : matching                                     min =          1
Treatment model: logit                                        max =          1
------------------------------------------------------------------------------
             |              AI robust
             | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
ATET         |
       treat |
   (1 vs 0)  |      1.736     0.2443     7.11   0.000        1.257       2.215
------------------------------------------------------------------------------
```

**注意:** 未复现 Abadie-Imbens 的 AI 稳健标准误，因此 se/z/p/ci 为 NaN，而不是一个看似合理的猜测值。

### `treatment_effects_ra`

**Stata 指令:** `teffects ra (depvar covars) (treat)`

回归调整法处理效应：在处理组与对照组分别拟合结果模型，再对估计量的总体平均预测差（`ate` 对所有个体、`atet` 对处理组）。点估计精确；标准误未复现，因为 sandwich 由 Stata 内置 `gmm` 计算，因此 se/z/p/ci 为 NaN。

**签名**

```python
ws.treatment_effects_ra(response: 'Any', treatment: 'Any', covariates: 'Any', *, estimand: 'str' = 'ate', add_constant: 'bool' = True) -> 'TreatmentEffectsRaResults'
```

**示例**

```python
print(ws.treatment_effects_ra(base['y'] + base['yb'], base['yb'], base[['x1','x2']].to_numpy()).ate)
```

**输出**

```text
None
```

### `var_granger`

**Stata 指令:** `vargranger`

对已拟合 VAR 的格兰杰因果 Wald 检验，输出 Stata 的方框表：每个方程标题下逐个列出被排除变量，再加一行 ALL 做联合检验，每行 70 字符。统计量来自 `granger_causality` 所做的同一个 Wald 检验；注意 `granger_causality(a, b)` 表示**方程 a 排除 b**——参数名叫 `causing` 但装的是方程名，写反会静默对调两个 chi2 值。

**签名**

```python
ws.var_granger(fitted: 'Any', *, separator: 'int | None' = None) -> 'VarGrangerResults'
```

**示例**

```python
ws.var_granger(ws.VAR(base[['y1','y2']], lags=1).fit())
```

**输出**

```text
   Granger causality Wald tests
  +------------------------------------------------------------------+
  |          Equation           Excluded |   chi2     df Prob > chi2 |
  |--------------------------------------+---------------------------|
  |                y1                 y2 | .025404     1    0.873    |
  |                y1                ALL | .025404     1    0.873    |
  |--------------------------------------+---------------------------|
  |                y2                 y1 |  .55296     1    0.457    |
  |                y2                ALL |  .55296     1    0.457    |
  +------------------------------------------------------------------+
```

**注意:** 即使只排除一个变量，每个方程块仍以 ALL 行结尾；Stata 就是这样打印的，该行与单行完全相同。

### `var_lmar`

**Stata 指令:** `varlmar`

已拟合 VAR 的残差自相关拉格朗日乘数检验：对 1 到 `mlag` 的每一阶，检验残差在该阶是否存在自相关。原假设为该阶无自相关。

**签名**

```python
ws.var_lmar(result: 'Any', *, mlag: 'int' = 2) -> 'LmarResults'
```

**示例**

```python
print(ws.var_lmar(ws.VAR(base[['y1','y2']], lags=1).fit(), mlag=1))
```

**输出**

```text
None
```

### `var_select_order`

**Stata 指令:** `varsoc varlist, maxlag(#)`

`ws.var_select_order` 给出 VAR 的滞后阶选择准则：对每个候选阶数给出最终预测误差、AIC、HQIC 与 SBIC，并按各准则分别给最小者加星。四个准则经常不一致，Stata 是各自加星而不是替你选一个。

**签名**

```python
ws.var_select_order(data: 'np.ndarray | pd.DataFrame', *, maxlag: 'int' = 4, trend: 'str' = 'c', names: 'list[str] | None' = None, exog: 'Any' = None, constant: 'bool' = True) -> 'VarSocResults'
```

**示例**

```python
print(ws.var_select_order(base[['y1','y2']].to_numpy(), maxlag=2))
```

**输出**

```text
None
```

### `var_stable`

**Stata 指令:** `varstable`

`ws.var_stable` 检查已拟合 VAR 的特征值稳定性条件：伴随矩阵各特征值的模与其特征值并列。当所有模都严格落在单位圆内时过程稳定，Stata 会把不满足的标出来。

**签名**

```python
ws.var_stable(result: 'Any') -> 'VarStableResults'
```

**示例**

```python
print(ws.var_stable(ws.VAR(base[['y1','y2']], lags=1).fit()))
```

**输出**

```text
None
```

### `var_wle`

**Stata 指令:** `varwle`

`ws.var_wle` 给出 VAR 的 Wald 滞后排除检验：对每个方程，检验每一阶的系数是否联合为零，另加一行 ALL。统计量由系数协方差构造的 Wald chi2，因此需要整个滞后块，而不是逐个系数。

**签名**

```python
ws.var_wle(result: 'Any') -> 'VarWleResults'
```

**示例**

```python
print(ws.var_wle(ws.VAR(base[['y1','y2']], lags=1).fit()))
```

**输出**

```text
None
```

### `varbasic`

**Stata 指令:** `varbasic dlny, lags(1) irf`

估计 VAR 并登记脉冲响应函数（Stata `varbasic`）。`varbasic ..., irf` **只打印估计块**——响应需用 `irf_table`，对应 Stata 的 `irf table irf`。`lags(p)` **只保留滞后 p 期**，不是 1..p，因此非 p 倍数步的响应恒为 0。筛选交给 pandas；`subset` 遵守 R3.4，在估计前按 `data.loc[subset]` 施加，样本即数据框所含内容。

**签名**

```python
ws.varbasic(data: 'pd.DataFrame', variables: 'Sequence[str] | str', *, lags: "'int | Sequence[int]'" = (1, 2), trend: 'str' = 'c', time: 'str | None' = None, subset: "'Any | None'" = None) -> 'IrfResults'
```

**示例**

```python
import numpy as np
import pandas as pd
rng = np.random.default_rng(11)
y = np.zeros(60)
for _t in range(1, 60):
    y[_t] = 0.6 * y[_t - 1] + rng.normal()
frame = pd.DataFrame({'t': range(1, 61), 'dlny': y})
fit = ws.varbasic(frame, 'dlny', lags=1, time='t')
```

**输出**

```text
None
```

### `varstable_table`

**Stata 指令:** `varstable`

本包统一的 `XXX_table(result).plot()` 拼写下的特征值稳定性表。`ws.varstable(result)` 已返回同一对象；这个别名只为让所有绘图入口读起来一致——`rvf_table(res).plot()`、`varstable_table(res).plot()`。

**签名**

```python
ws.varstable_table(result: 'Any') -> 'Any'
```

**示例**

```python
import numpy as np, pandas as pd, westata as ws
rng = np.random.default_rng(12)
frame = pd.DataFrame(rng.normal(size=(120, 2)), columns=['y1', 'y2'])
print(type(ws.varstable_table(ws.VAR(frame, lags=1).fit())).__name__)
```

**输出**

```text
None
```

### `vec_lmar`

**Stata 指令:** `veclmar`

已拟合 VECM 的残差自相关拉格朗日乘数检验，即 `var_lmar` 的 VECM 对应物。它作用于差分后的残差，因此滞后编号指的是差分而不水平值。

**签名**

```python
ws.vec_lmar(result: 'Any', *, mlag: 'int' = 2) -> 'LmarResults'
```

**示例**

```python
print(ws.vec_lmar(ws.VECM(base[['y1','y2']].to_numpy(), coint_rank=1, lags=2, names=['y1','y2']).fit(), mlag=1))
```

**输出**

```text
None
```

### `vec_rank`

**Stata 指令:** `vecrank varlist, lags(#)`

Johansen 协整秩检验，含 trace 与最大特征值两种形式及其 5% 临界值。`lags` 按 Stata 的习惯计 VAR 的滞后阶数；`lags(1)` 单独处理，因为一阶滞后没有可剔除的滞后差分，简秩回归两侧都只对常数取残差。

**签名**

```python
ws.vec_rank(data: 'Any', *, lags: 'int' = 2, trend: 'str' = 'constant', show_max: 'bool' = False, level99: 'bool' = False, notrace: 'bool' = False, ic: 'bool' = False) -> 'VecRankResults'
```

**示例**

```python
print(ws.vec_rank(base[['y1','y2']].to_numpy(), lags=1))
```

**输出**

```text
None
```

**注意:** `trend` 只接受 "constant"；Stata 的其他趋势设定会被拒绝，而不是近似处理。

### `vec_stable`

**Stata 指令:** `vecstable`

已拟合 VECM 的特征值稳定性条件。注意该 VECM 必须确实存在短期块可供检验：`lags=1` 时没有短期块，检验会报错而不是返回空表。

**签名**

```python
ws.vec_stable(result: 'Any') -> 'VecStableResults'
```

**示例**

```python
print(ws.vec_stable(ws.VECM(base[['y1','y2']].to_numpy(), coint_rank=1, lags=2, names=['y1','y2']).fit()))
```

**输出**

```text
None
```

