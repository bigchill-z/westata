# westata 用户文档字符串规范（docstring + API 手册 prose）

> 状态：**规范已定稿**（2026-12-13），全量迁移按本文件执行。
> 适用范围：`src/westata/**` 中所有「对用户暴露」的函数、类、方法（判据同
> `docs/API_CONVENTIONS.md` R1.1：出现在任一 `__all__` 中，或其公共方法/属性）。
> 配套：`docs/api_source/WRITING_CONTRACT.md`（prose 的生成管线）、
> `docs/API_CONVENTIONS.md`（接口规范 R1–R6）。

---

## 0. 这份规范解决什么问题

用户调用 `help(ws.margins)` 时看到的是一个 29 个参数、只写了 7 个的 docstring；
调用 `ws.newey_west` 时看不到它已弃用、替代者是谁；`cov_type`/`method`/
`weight_type` 这类枚举参数从不列出候选值，用户只能去翻源码常量或从报错里猜。
这不是「写得少」，是「界面不完整且不一致」。

本规范把「完善的对用户友好文档」拆成可机械校验的条目，避免 159 个源文件、
300+ 导出各写各的。

---

## 1. 六条已定决策（本次迁移的输入）

| # | 决策 | 落地位置 |
|---|---|---|
| 1 | **NumPy/SciPy 风格**，section 顺序固定 | docstring |
| 2 | **枚举参数列出全部候选值**，并标注代码常量来源；按「本函数实际接受值」写，因族而异时写实际子集 | docstring + prose |
| 3 | **全量**（源码 docstring + API 手册 prose） | 两者都改 |
| 4 | **Examples 用伪代码**，不要求可执行 doctest | docstring Examples 段 |
| 5 | **Stata 对应为强制段落**：摘要/扩展描述写对应命令，Notes 写数值一致性声明 | docstring + prose(`stata` 字段) |
| 6 | **docstring 用英文**；prose 维持现有中英双语 | docstring / prose 各自 |

---

## 2. docstring 标准模板（英文，NumPy 风格）

Section 顺序固定如下。`---` 分隔线长度与标题文字等长。仅「Summary」与
「Parameters」（但有例外，见 §2.1）必填，其余按内容有无取舍，但**出现时顺序不得颠倒**。

```python
def command(result, *, method="normal", cov_type=None):
    """One-line summary: what it computes and which Stata command it mirrors.

    Extended description: when to use it, what the Stata command does, the
    option-to-argument mapping (``estat foo, bar`` -> ``bar=``), and any
    behaviour that surprises a Stata user. Keep it factual.

    Parameters
    ----------
    result : fitted result
        What to pass and where it comes from.
    method : {'normal', 'iid', 'fstat'}, default='normal'
        Meaning of every value. Enum source: ``westata.postestimation.hettest._METHODS``.
    cov_type : {'nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'cluster', 'HAC'} or None, optional
        Stata ``vce()``. Enum source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``;
        this command accepts the full set. 'robust' is an alias resolved to HC1.

    Returns
    -------
    ResultType
        One sentence, then the attributes a caller actually reads:
        ``statistic``, ``pvalue``, ``params`` / ``bse`` / ``pvalues``, ``e``.

    Raises
    ------
    ValueError
        Which bad inputs fail; name Stata's ``r(...)`` code where known.

    See Also
    --------
    related_command : Why you would reach for it instead.

    Notes
    -----
    Correspondence to Stata: command name and the exact options/ado that define
    the behaviour. Numerical consistency statement -- measured against StataNow
    19.5 output, or "matches to N digits", or "known to differ in the Nth digit".
    Never claim a match that was not measured. Methodological reference (paper /
    manual) when one exists.

    Examples
    --------
    Pseudocode (not executed). Show the shape of a call, not a literal run::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        result = command(model, method="iid")   # equivalent to Stata: estat foo, iid
        result.pvalue
    """
```

### 2.1 例外与必填口径

- **Summary 必填**：一句话，含「做什么 + 对应 Stata 命令」。纯 Python 辅助（无
  Stata 对应）写 `(no Stata equivalent)` 并说明。
- **Parameters 必填，且必须完整**：签名中每个参数（含 `*`/`**` 之前与之后）都要
  有条目；数量必须与 `inspect.signature` 一致（机械校验项 C2）。弃用函数即使
  要转发也要写。
- **枚举候选值必填**：见 §3。
- **Returns 必填**：结果对象类型 + 调用者真正读取的属性名。结果类自身用
  `Attributes` 段（见 §2.2）。
- **Examples 必填（伪代码）**：至少一段，含「等价 Stata 语法」一行注释。
- **Raises / See Also / Notes**：有内容才写，出现时按上表顺序。

### 2.2 类 docstring 模板

类用 `Attributes` 段列出字段，其余段与函数相同（Summary、Extended、
See Also、Notes、Examples 按内容取舍）。结果类的 `Attributes` 必须覆盖
`__slots__`/dataclass 字段中用户会读的那些，并标注取值域（如枚举、仅
`method="fstat"` 才有值）。

---

## 3. 枚举参数候选值写法（决策 2 细则）

1. 一行写全候选值：`param : {'a', 'b', 'c'}, default='a'`。
2. **标注唯一代码来源**：`Enum source: ``westata.<module>.<CONSTANT>``.`
3. **写本函数实际接受值**，不是全局全集。例：IV 族的 `cov_type` 不接受
   HC2/HC3（`_IV_COV_TYPES`），xtpcse 的 `weight_type` 只收
   `iweight`/`aweight`——都写实际子集，并注明来源常量。
4. 有别名时明说：`'robust' is an alias resolved to <canonical> (Stata vce(robust)).`
5. 常量来源必须真实存在；写之前读源码确认（工作区规则「源码是契约唯一真相」）。

常见枚举来源（写 docstring 前核对，勿凭记忆）：

| 参数 | 来源常量 | 候选值 |
|---|---|---|
| `cov_type` | `westata.vce.dispatch.SUPPORTED_COV_TYPES` | nonrobust, HC0–HC3, cluster, HAC（各族可收窄） |
| `weight_type` | `westata.data.weights.WEIGHT_TYPES` | fweight, aweight, pweight, iweight（各族可收窄） |
| `mtest` | `westata.postestimation.mtest.MTEST_METHODS` | bonferroni, holm, sidak, noadjust |
| `method`（hettest） | `westata.postestimation.hettest._METHODS` | normal, iid, fstat |
| `method`（contrast） | `westata.postestimation.contrast._METHODS` | r, g, a |
| `adjust`（contrast） | `westata.postestimation.contrast._ADJUST_METHODS` | noadjust, bonferroni, sidak, scheffe |
| `style`（summary） | `westata.results.summary._VALID_STYLES` | 读源码确认 |

---

## 4. prose（API 手册）字段规范

沿用 `WRITING_CONTRACT.md` 的 entry 格式，不新增字段。本次迁移对 prose 的
要求是「内容按 §1 决策对齐」，而非改结构：

- `stata`（必填）：对应 Stata 命令 + 关键选项（决策 5）。
- `en` / `zh`：一段话说清做什么、返回什么、意外行为；中英说同一件事。
- 枚举候选值（决策 2）：在 `en`/`zh` 里写清该函数实际接受的候选值。
- 数值一致性声明（决策 5）：写进 `en`/`zh`，或 `notes_en`/`notes_zh`；
  形如 "verified against captured StataNow 19.5 output"（已测）或明确的已知差异。
  未测不得声称一致。
- `example`：保持可执行（由 `collect_api_reference.py` 运行），用顶层已导出的
  真名；这与 docstring 的伪代码 Examples 是两回事，不要混用。

---

## 4.5 运行时注入的 `level` 参数（`_level.py`）

`westata._level.install_level_option` 会给**每一个**有 `fit()` 的估计器类注入一个
keyword-only 的 `level=None`（通过 `functools.wraps` + 显式 `__signature__`，
使 `inspect.signature` 能看到它）。因此：

- 校验器 C2 会把 `level` 计入 `fit()` 的签名参数；
- **每个估计器类的 `fit()` docstring 的 Parameters 段都必须写 `level`**，
  即使源码里没有这个形参——因为用户在 `help()`/`inspect.signature` 里看得到它。
- 统一描述：`level : float or None, optional — Confidence level for reporting intervals;
  a fraction in (0, 1) or a Stata-style percentage in (1, 100); Enum source: n/a
  (validated by westata._level.normalize_level). Stata equivalent: level(#).`
- 若某 `fit()` 自身已声明 `level`（如 `margins` 等），按其真实语义写，不要套用上面的模板。

---

## 5. 机械校验项（供 `scripts/check_docstrings.py` 实现）

| 编号 | 检查 | 失败含义 |
|---|---|---|
| C1 | 每个导出 API 有 docstring，且首行非空摘要 | 缺文档 |
| C2 | docstring 的 Parameters 条目集合 == `inspect.signature` 参数集合 | 参数缺写/多写 |
| C3 | 枚举参数（值域为有限字符串集）docstring 列出全部候选值，且含常量来源标注 | 候选值缺失 |
| C4 | 含 Returns 段；类含 Attributes 段 | 返回/属性未写 |
| C5 | 含 Examples 段且含等价 Stata 语法行 | 无例子 |
| C6 | 摘要或 Notes 含 Stata 命令；Notes 含一致性声明 | Stata 对应/一致性缺失 |
| C7 | prose 有 `stata` 字段且 `en`/`zh` 均非空 | 手册 prose 缺失 |

校验器对「有 Stata 对应」的判定以源码/`TEST_COMMANDS` 为准，无法机械判定的
（如纯 Python helper）走登记例外，例外必须写明依据（参照 `API_CONVENTIONS.md`
对 ALLOWED 表的纪律）。

---

## 6. 写作纪律（工作区规则在本任务的具体化）

1. **源码是唯一真相**：签名、候选值、返回属性一律先读源码再写，不凭描述。
2. **不能将错就错**：枚举文档写实际接受值；发现实现与文档不符，先修实现或记录
   到 `error.md`/`options.md`，不写一份「看起来对」的假文档。
3. **互斥写入**：并行迁移按模块族分配文件所有权，任一文件只有一个 owner。
4. **编码**：源码为 LF；批量改写用 `read_bytes`/`write_bytes`，不引入 CRLF，不动
   注释里的换页符（`API_CONVENTIONS.md` R5.5 的教训）。无 BOM。
5. **通用问题入 `error.md`**：迁移中发现的跨模块文档缺陷，记录一次，避免重复踩。
