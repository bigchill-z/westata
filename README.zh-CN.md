# westata

Stata 口径的计量经济学实现，API 沿用 statsmodels 风格。

> **在看到具体数字之前，请先读这一节。** `westata` 是版本 0.3.7 的个人研究库。
> 101 条注册命令中，独立复测里 **有 10 条命令的参数与标准误达到机器精度**，
> 其余给出实测数值和原因，不做隐藏。每条命令在注册表里带一个证据等级。
>
> | 命令 | 实测最大相对偏差 | 原因 |
> |---|---|---|
> | `xtgls` | 5.5e-07 | 跨方程 Sigma 秩亏（组数多于期数）时，它曾是本表最差项（**3.4e+00**）。**已修复**：Stata 的 `xtgls.ado:357` 用 `syminv()`——**对称主元 SWEEP** 产生的 g2 广义逆，不是 Moore–Penrose 伪逆。按此实现后 `e(b)`/`e(V)` 复现到 5.5e-07；穷举 593,775 个秩 6 主元集合，恰好 1 个匹配，说明规则是被辨识的而非拟合的。 |
> | `teffects nnmatch` | 7.1e-02 | **仅标准误**；点估计精确（3.6e-15）。内部调用编译版 Mata。 |
> | `frontier` | 4.3e-02 | 仅 `distribution(exponential)`，测试数据上 `sigma_u` 近乎不可识别。在 Stata 估计值处似然完全一致。 |
> | `bsqreg` | 3.0e-02 | Bootstrap VCE。系数精确（3.4e-16）；重抽样估计量在任何有限重复数下都未收敛。 |
> | `permute` | 1.2e-02 | Stata 的洗牌顺序无法从输出反推。 |
> | `arima` | 5.5e-03 | 优化器停止点不同；我们的似然值**更高**。 |
> | `rreg` | 1.0e-03 | 最终 biweight 权重。 |
> | `xtlogit, pa` | 1.1e-03 | GEE 工作相关矩阵处理（P9 fixture 实测）。在 `retest/stata_output/panel.md` 的 30×6 参考面板上同一命令只有 **2.4e-07**，所以量级依数据而变。 |
> | `xttobit` | 2.3e-05 | 仅 `_cons` 行，且是 **Stata 自己的停止点**：在 Stata 的估计点处似然**更低**（`-160.4907664596`）、得分约 `6e-05`，而我们处 `-160.4907664594`、得分 `<1e-6`。不在该平坦方向上的斜率一致到 1e-07。 |
> | `heckman` | 1.9e-05 | 两步法标准误。后加的 ML 路径是独立的精确估计。 |
>
> 有一项能力**缺失而非近似**：`teffects nnmatch, biasadj()` 抛 `UnsupportedError`。
>
> 以上数值取自独立复测（386 个对照点，对真实 Stata 运行）的最差情况。库的绝大部分远好于这些上界——
> 250 个对照点达到机器精度——但会真正影响你的就是这些，所以放在最前面。

`westata` 回答一个问题：**同一份数据，在 Python 里跑出的数字，和 Stata 打印出来的是不是一样？**

- **API 沿用 statsmodels** —— `Model.from_formula(...).fit()`，返回对象带 `params`、`bse`、
  `pvalues`、`conf_int()`、`cov_params()`。结果对象是鸭子类型，已有的 statsmodels 下游代码不用改。
- **数值沿用 Stata** —— 小样本修正、权重语义、因子变量编码、自由度与自由度拆分，按对应的
  Stata 手册条目实现，而不是"接近即可"。
- **结论可审计** —— 每条命令在 `tests/conformance/registry.yml` 里带一个证据等级，不声明自己
  证明不了的事。

## 状态

| | |
|---|---|
| 测试 | **全量 `pytest -q` 通过** |
| 覆盖命令 | 101 条注册条目 |
| 证据等级 | **59 × E3**，28 × E2，15 × E1 |
| 独立复测 | 386 个对照点，对真实 Stata 运行（`retest/`） |
| 同数据对照 | 21 条命令、71 个参数，逐值比对（`docs/GUIDE.md`）|

对照基准是 **StataNow 19.5 (MP)**，通过 `pystata` 调用。捕获结果已入库，因此比对可以在没有
授权的情况下重放。

## 安装

`westata` 已发布到 PyPI：

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install westata
```

Linux 或 macOS 上第二行是 `./.venv/bin/python -m pip install westata`。

要从源码开发，用 editable 安装：

```bash
git clone https://github.com/bigchill-z/westata.git
cd westata
python -m venv .venv
.venv/Scripts/python.exe -m pip install -e ".[test]"
```

Linux 或 macOS 上把最后一行换成 `./.venv/bin/python -m pip install -e ".[test]"`。

要求 Python ≥ 3.10。`numpy`、`pandas`、`scipy`、`statsmodels`、`patsy`、`pyfixest`（HDFE）、
`linearmodels`（IV 与面板）与 `pyyaml` 会自动装好——**后三个不装就无法 import**。

`arch` 是真正可选的，只有 GARCH 与 Phillips–Perron 检验需要：

```bash
.venv/Scripts/python.exe -m pip install -e ".[test,arch]"
```

不装时那些命令会抛 `UnsupportedError` 并指出该装哪个 extra，对应测试跳过而不是失败。

## 快速开始

下面每一行都实际执行过，数据是 `docs/data/auto.csv`（Stata 自带的 auto 数据）。

```python
import pandas as pd
import westata as ws

df = pd.read_csv("docs/data/auto.csv")

# 带因子变量与聚类标准误的 Regress（对应 regress）
res = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit(
    cov_type="cluster", cov_kwds={"groups": df["foreign"]},
)
print(res.summary(style="stata"))          # Stata 版式
```

系数名沿用公式里的写法，因子水平是 `C(foreign)[T.1]` 这样的字面名，`test` 与 `lincom` 按名精确
匹配（`*` 可作通配符）：

```python
res.test("weight")                        # 单个约束
res.test("weight", "C(foreign)[T.1]")     # 联合检验
res.lincom("weight + 1000*C(foreign)[T.1]")
```

同一份数据上的其他模型：

```python
# 分位数回归（qreg）—— 中位数
ws.QuantileRegress.from_formula("mpg ~ weight + C(foreign)", df).fit()

# 稳健回归（rreg）
ws.RobustRegress.from_formula("mpg ~ weight", df).fit()

# 方程组（sureg）：每条方程一个列表元素
ws.SeeminglyUnrelatedRegress.from_formula(["price ~ weight + mpg", "mpg ~ weight + foreign"], df).fit()
ws.SeeminglyUnrelatedRegress.from_formula(
    ["price ~ weight + mpg", "mpg ~ weight + foreign"], df
).fit(cov_type="robust")                  # 稳健 VCE

# 截断回归（tobit）。`lower` 是 from_formula 的参数，不是 fit 的。
# rep78 有缺失值，会被剔除（74 → 69）。
ws.Tobit.from_formula("rep78 ~ weight + mpg", df, lower=0).fit()
```

出表：

```python
base = ws.Regress.from_formula("mpg ~ weight", df).fit()
full = ws.Regress.from_formula("mpg ~ weight + C(foreign)", df).fit()
print(ws.etable([base, full], model_names=["基础", "完整"]))
```

Stata 的 `logit ..., or` 输出优势比；给 `summary` 传 `odds_ratio=True`：

```python
# `foreign` is a category in auto.dta, so build an indicator first.
df["high_mpg"] = (df["mpg"] > df["mpg"].median()).astype(int)
print(ws.Logit.from_formula("high_mpg ~ weight + C(foreign)", df).fit().summary(odds_ratio=True))
```

## 命令覆盖

按族分类。完整清单与逐命令用法见 [docs/GUIDE.md](docs/GUIDE.md)。

| 族 | Stata 命令 |
|---|---|
| 线性与工具变量 | `regress`、`ivregress 2sls/liml/gmm`、`eivreg`、`reghdfe`、`areg`、`nl` |
| 面板 | `xtreg fe/re/be/fd`、`xtlogit`、`xtpoisson`、`xtnbreg`、`xttobit`、`xtgls`、`xtpcse`、`xtabond`、`xtivreg` |
| 离散选择与计数 | `logit`、`probit`、`ologit`、`oprobit`、`poisson`、`nbreg`、`ztp`、`ztnb`、`tnbreg` |
| 受限因变量 | `tobit`、`truncreg`、`intreg`、`heckman`、`etregress` |
| 分位数与稳健 | `qreg`、`sqreg`、`bsqreg`、`rreg` |
| 方程组 | `sureg`、`mvreg`、`manova` |
| 因果推断 | `teffects nnmatch/ra/ipw/aipw`、`didregress`、`xtdidregress`、`synth`（扩展，按量 E2）、`synth2`（非图形，按量 E2） |
| 时间序列 | `arima`、`arch`/`garch`、单位根检验 |
| 后估计 | `test`、`lincom`、`margins`、`predict`、`esttab` 风格的 `etable` |

## 权重语义

Stata 的四种权重在本库里是**分开实现**的，不是都折成一种：

| Stata | `weights_type` | 语义 |
|---|---|---|
| `fweight` | `"fweight"` | 频数权重，等价于按权重展开行。**这是实测的**：`qreg [fweight=w]` 与展开后重估的结果逐位相同，和 `[U] 20.24.1` 的原文一致。 |
| `aweight` | `"aweight"` | 解析权重，方差按 `1/w` 缩放。 |
| `pweight` | `"pweight"` | 抽样权重，隐含稳健 VCE（与 Stata 一样）。 |
| `iweight` | `"iweight"` | 重要性权重，只影响迭代，不影响样本量。 |

有效样本量的定义随权重类型变化，直接影响 HC1 这类自由度修正，所以库内部把"有效 N"
和"行数"分开处理。

## 证据分级

每个命令在注册表里有等级，含义是**这条命令被独立复测到了什么程度**，不是"作者有多自信"。

| 等级 | 含义 | 数量 |
|---|---|---|
| **E3** | 在复测覆盖的每一次调用上，`e(b)` 与 `e(V)` 与真实 Stata 全精度一致 | 53 |
| **E2** | 有真实但可界定的差异；可用，但需知道边界 | 26 |
| **E1** | 至少一次调用上明显偏离，或未被复测覆盖 | 15 |

复测本身也在仓库里：`retest/sweep.py` 会重跑对照，并且**只要注册表的等级高于实测支持的程度
就报错退出**。虚报等级被视为缺陷，不是"文档问题"。

## 与 Stata 的同数据对照

`docs/GUIDE.md` 里有 21 条命令的逐参数对照，全部来自
`docs/comparison.json`——同一份数组分别送进 Stata 和 westata，取全精度 `e(b)`/`e(V)` 比对。

结果概览：

| | |
|---|---|
| 对照命令数 | 21 |
| 参数行数 | 71 |
| 达到机器精度（< 1e-12） | **10** |
| 优于 1e-9 | **16** |
| 最差一例 | **5.80e-05**（`xtpoisson, fe` 的标准误）|

数字由脚本生成，不是手写：`docs/build_doc_data.py` → `docs/collect_comparison.py` →
`docs/comparison.json` → `docs/generate_guide.py`。不在 JSON 里的数字不会出现在表中。

## 值得知道的设计取舍

- **不做静默近似。** 未实现的能力抛 `UnsupportedError`，而不是返回一个"差不多"的结果。
  例如 `vce(jackknife)` 尚未实现时会明确报错，绝不退化成稳健标准误。
- **参数尺度按 Stata 存。** `e(V)` 停留在估计时的尺度上（如 `lnsigma`、`lndelta`），
  派生的 `sigma`/`alpha` 另带 delta 法的标准误。混用两者是这类库最常见的错误。
- **似然类命令停在 Stata 停的地方。** 若继续优化能得到更高的似然，我们不做——那会与
  Stata 的数字不一致，而这不是这个库想要的结果。这类差异在文档里如实标注。
- **两处不可达是证明过的，不是没做完。** 秩亏系统的广义逆不唯一；`teffects nnmatch` 与
  部分 `qreg` 依赖编译字节码，没有可读源码。

## 目录结构

```
src/westata/
  estimators/       各估计器（54 个可 from_formula 的模型）
  vce/              稳健、聚类与小样本修正
  postestimation/   test / lincom / margins / predict
  conformance/      证据注册表的读取与校验
  results/          统一的结果对象
tests/              6437 个测试（6434 通过、3 跳过）；conformance 捕获（含 synth/synth2 fixtures）均已提交，无需 Stata 授权即可重放
retest/             对真实 Stata 的复测（需要授权）
docs/               GUIDE.md、对照数据、生成脚本
```

## 文档

| 文件 | 内容 |
|---|---|
| [docs/GUIDE.md](docs/GUIDE.md) | 完整使用指南：命令映射、逐参数对照、已知偏差（英文） |
| [docs/GAP_REGISTER.md](docs/GAP_REGISTER.md) | 每个未解决差异的排查记录与结论 |
| [docs/USING_WITH_STATA.md](docs/USING_WITH_STATA.md) | 哪些量与 Stata 可互换，哪些不可 |
| [docs/TESTING_SOP.md](docs/TESTING_SOP.md) | **与 Stata 对不上时怎么修**：从实跑捕获基准、改实现、改测试到登记证据的完整流程，含六个已踩过的陷阱 |
| [docs/DOCSTRING_SPEC.md](docs/DOCSTRING_SPEC.md) | 公开函数/类的文档字符串规范（NumPy 风格、完整参数、Stata 对应、`Enum source:` 标记）；机械检查见 `python scripts/check_docstrings.py --check` |
| [CHANGELOG.md](CHANGELOG.md) | 版本变更与已知局限 |

## 0.4.1 新增与变更

八个命令获得新能力，其中两项行为变更**会改变数字**：

| 功能 | 作用 | 与 Stata 的实测 |
|---|---|---|
| `GARCH(archm=True)` | ARCH-in-mean。回归元是**滞后**条件方差，均值方程与方差方程互相递归，故走自建似然而非 `arch` 包。 | 三个方差参数吻合到 `6e-4`；`e(ll)` `-1151.762` 对 `-1151.836`。 |
| `GARCH` 支持负 `beta` | `arch` 强制 `beta >= 0`，数据要求负值时估计被卡在边界；此时改用自建似然重新拟合。 | `beta -.0775982` 对 `-.07730527`。 |
| `ARIMA` 默认 trend | 现在**每个差分阶数**都含常数。旧规则在 `d > 0` 时丢掉它；Stata 一律拟合，且 `d = 1` 时那是漂移项。 | 四个阶数吻合到 `1.2e-7`。 |
| `regress(mse1=True)` | 把误差均方断言为 1，故 `e(rmse)` 精确为 `1.0`。`e(mss)`/`e(rss)`/`e(r2)` 与系数均不变。 | `e(rmse)` `1.0000000` 对 `1.0000000`。 |
| `nl` 响应含缺失 | 剔除这些行而非报错。只按**表达式引用**的列判断——按整帧剔除也会删掉缺失在**权重**列的行，而那在样本外是合法的。 | `e(ll)` 差 `1e-10`、`e(N)` 精确。 |
| `nl(hasconstant=)` | 当自动推断未识别常数项时手工声明。名字受校验，且与 `noconstant` 互斥。 | `df_m`/`r2` 逐位。 |
| `teffects psmatch(nn_variance=)` | 方差阶段的匹配数，即 `vce(robust, nn(#))` 里的 `nn()`，与点估计的 `nn()` 分开。默认为 Stata 的 2。 | `nn_variance=2` 时 `677.9562`；Stata `677.9564`。 |
| `teffects psmatch(psm_adjustment=)` | Abadie-Imbens (2016) 第一阶段修正，即 `teffects psmatch` 打印的那一支。**默认开启**，因为 Stata 的默认就是带修正的分支；`False` 选中 Stata 的 `nocorrection`。 | 默认 `751.8994`，`nocorrection` `765.7108`；Stata `751.8995` / `765.7108`。 |
| `estat granger` | `didregress` 后的无预期效应检验。 | `F(6, 59)` 自由度精确；统计量见下表。 |

两项限制**有实测依据**而非假设，已写入 [CHANGELOG](CHANGELOG.md)：
`didregress vce(hc2)` 保持拒绝，因为反解其有限样本因子会得到**负的**吸收变量数；
ARIMA 的 `diffuse`/`condition` 未提供，因为默认路径已是 Stata 的 `plain` 似然（差 `2e-7`）。

**已知偏差**（0.4.1 新增两行）：

| 命令 | 最差相对差 | 原因 |
|---|---|---|
| `estat granger` | `5.5e-01` | **仅统计量**——`F(6, 59)` 自由度与 Stata 精确相同。残差来自 `_abs_hat_correct`，其定义在 `lmataado.mlib` 内。 |
| `teffects psmatch` | `7.6e-07` | **仅标准误，现已到舍入级别。** `nn(#)` 与 `vce(robust, nn(#))` 的方差把点估计的 `nn()` 与方差阶段的 `nn()` 当作两个独立计数。残差：在 16,177 行的 cps 夹具上 ATET 精确到 `1.3e-12`、标准误到 `7.6e-07`，在 nsw_dw 上为 `2.3e-10`。 |
## 已知缺口

9 条 E1 命令见开头的表格，详细排查过程在 `docs/GAP_REGISTER.md`。此外：

- `teffects nnmatch, biasadj()` 未实现（抛 `UnsupportedError`）。
- 部分 Stata 选项未覆盖（如 `vce(jackknife)`、若干 `margins` 子选项）。
- `ws.synth` 已实现**默认路径 + 扩展功能**（`unitnames`、`var(period)`、
  `keep()`/`replace`、四个优化器参数、Stata 经 `*` 转发的 `ml` 选项、
  `nested`/`allopt` 算法等价实现）。`ws.synth2` 已实现 **`synth2` 的全部
  非图形功能**：拟合统计、6 列平衡表、空间安慰剂（含 cutoff 与逐期双侧/右侧/
  左侧 p 值）、时间安慰剂、留一法包络。两者均按量定级 **E2**：公式层
  （`V`/`bal`/`U_wt`/`V_wt`/`r2`/`att`）达机器精度，重跑链路继承
  `ws.synth` 秩亏 QP 的差异（实测界见
  [与 Stata 对照说明](docs/USING_WITH_STATA.md) 与 registry）。
  **仍拒绝** `figure`/`nofigure`/`savegraph`/`show`（图形）、Stata
  `frame()`/`symbol()`、任何参数推断；**不承诺整体 E3 / 逐位一致**。详见
  [synth 设计规格](docs/superpowers/specs/2026-11-09-synth-b-design.md) 与
  [synth2 设计规格](docs/superpowers/specs/2026-11-11-synth2-design.md)。
- 本库不做数据管理：没有 `use`、`merge`、`reshape`、`egen` 的对应物，输入是 pandas DataFrame。

---

**许可证**：MIT，见 [LICENSE](LICENSE)。
**贡献**：这是个人项目，不设贡献流程；问题请开 issue，附上可复现的 Stata 与本库输出。

## 已接受的差异：VECM 协整块的 `chi2`

`vec` 的 `Cointegrating equations` 块中的 `chi2` 是 beta 自由项的联合 Wald 统计量
`b' V_beta^-1 b`。Stata 把输入协方差 `V_beta` 保存在内部，其非对角项至关重要（在
`mpyr.dta` 上相关系数为 `-0.3986`：正确的联合形式为 794.115468，与 Stata 的 794.1155
一致，而只算对角和为 927.74）。两边的 `P>chi2` 都是 `0.0000`。本包保留只算对角的值并
记录此差异，详见 [GUIDE](docs/GUIDE.zh-CN.md)。`vec` 表中其余内容（包括协整 `_cons`）
都与 Stata 精确一致。
