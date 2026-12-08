# 每日全量回归测试报告 — 2026-12-06

> 只读巡检任务：未修改任何源码，未 `git commit`，未 `push` 到 PyPI。
> 唯一写入：本报告、`tests/daily_regression_status.log`（本次因非全绿**未写**）、`error.md` 追加条目，以及原始日志 `evidence/_daily_pytest_raw_2026-12-06.log`。

## 1. 结论

**本次全量：1 个稳定失败（非 flaky），11295 passed / 22 skipped / 0 error，耗时 44:16；该失败已于当日修复。**

失败用例：`tests/test_version_consistency.py::test_runtime_version_matches_pyproject`
（`westata.__version__ = '0.6.15'`，`pyproject.toml` 声明 `'0.6.24'`）。
根因为**环境陈旧的 editable 安装元数据**，不是产品代码缺陷（详见第 5 节），
删除陈旧 `dist-info` 后该用例已通过。

## 2. 环境与基线

| 项 | 值 |
|---|---|
| 运行目录 | `D:\myCodeProject\statapy` |
| 解释器 | `.venv\Scripts\python.exe`（项目虚拟环境，未用全局 python） |
| 命令 | `.venv\Scripts\python.exe -m pytest tests/ -q` |
| HEAD | `d4879c82` |
| 开始时间 | 2026-12-06 03:00:27 |
| 结束时间 | 2026-12-06 03:44:44 |
| 总耗时 | **2656.93 s = 44:16** |
| 原始日志 | `evidence/_daily_pytest_raw_2026-12-06.log` |

### git status 摘要（开跑前，31 条；跑完后完全一致，无新增改动）

- 已跟踪改动 2 条：
  - ` M .gitignore`
  - ` D UNIMPLEMENTED_OPTIONS_STATA.md`
- 未跟踪 29 条，包括 `?? evidence/`、`?? NONEXACT_REPLICATION.md`、
  `?? tests/replica_s08/`、以及 `_*.py` / `_*.txt` 等仓库根部临时探针脚本（13 个）
  和 `scripts/_*.py`、`scripts/capture_full_output*.py` 等 9 个一次性脚本。

> 说明：仓库根部有大量未跟踪的临时脚本，属于遗留工作物；本次巡检按要求**未清理**。

## 3. 结果统计

| 指标 | 数量 |
|---|---|
| 已运行（collected & executed） | 11316 |
| 已通过（passed） | **11295** |
| 失败（failed） | **1** |
| 跳过（skipped） | 22 |
| 错误（error） | 0 |
| 警告（warnings） | 6570 |

**口径区分**：`skipped` 的 22 条**不计入通过**，它们是**未验证**项。

## 4. 失败用例清单

### 4.1 `tests/test_version_consistency.py::test_runtime_version_matches_pyproject`

断言信息（原文，GBK 控制台显示为乱码，此处为源码中的实际文本）：

```
AssertionError: westata.__version__ = '0.6.15'，pyproject.toml 声明 '0.6.24'。两者必须一致：版本号以前硬编码在 __init__.py 里，与 pyproject 漂移过。
assert '0.6.15' == '0.6.24'
tests\test_version_consistency.py:36
```

### 4.2 flaky 判定（按 error.md #65）

单独重跑 `tests/test_version_consistency.py` **3 次，3 次均失败**，报错数值逐字相同
（0.6.15 vs 0.6.24）。**稳定失败，不是 flaky。**

## 5. 疑似根因（已实测确认，不是推测）

`src/westata/__init__.py:292-300` 通过 `importlib.metadata.version("westata")` 读取版本，
无元数据时才回退到字面量 `"0.6.24"`。问题出在**元数据解析命中了旧的那份**：

```
sys.path 顺序（实测）
  ''  C:\...\Python310\python310.zip  ... .venv  .venv\lib\site-packages  D:\myCodeProject\statapy\src
importlib.metadata.distribution('westata') -> .venv\lib\site-packages\westata-0.6.15.dist-info  (0.6.15)  ← 胜出
候选（按 path 顺序）
  .venv\lib\site-packages -> westata-0.6.15.dist-info   version 0.6.15
  D:\myCodeProject\statapy\src -> westata.egg-info      version 0.6.24
```

关键机制（比 error.md #66 的描述更精确）：`importlib.metadata` 遍历时会按**发行版名做全局去重**，
同名发行版只保留 `sys.path` 中**最先出现**的那一个。`site-packages` 排在 `src` 之前，
因此陈旧的 `westata-0.6.15.dist-info` 永远压制 `src/westata.egg-info`（0.6.24）。
即使 `src/westata.egg-info` 是被本次 `pytest` 运行刚刚刷新重建的（mtime 2026/12/06 00:01:32），
也不会生效——**问题不在 egg-info 是否新鲜，而在 dist-info 陈旧且路径优先级更高**。

证据链：

- `.venv\lib\site-packages\__editable__.westata-0.6.15.pth` 和 `westata_src.pth` 都指向
  `D:\myCodeProject\statapy\src`；
- `.venv\lib\site-packages\` 里残留 `westata-0.6.15.dist-info`（mtime 2026/12/05 14:18:19），之后
  发布 0.6.16 → 0.6.24 期间**没有重新执行过 editable 安装**，dist-info 未随之更新；
- `src/westata.egg-info/PKG-INFO` 的 `Version: 0.6.24` 是正确的，只是排在后面被丢弃。

**性质判定**：这是**本地环境陈旧**导致的失败，产品代码的版本读取逻辑本身工作正常（它忠实报告了
「已安装发行版」的版本）。但它确实暴露了一个真实的健壮性缺口，见第 6 节。

## 6. 通用问题（已追加到 error.md #485）

原来 #66 只讲了「有两份元数据」和「要查 `distributions()` 来源」，但**没有讲清为什么胜出的是旧的
那一份**，也没给出「JSON 安装（直接写 dist-info、不再产生 egg-info）」这条更常见的触发路径。
本次补全为可直接套用的判据与修法，见 `error.md` 第 485 条。

**修法（已于 2026-12-06 04:47 执行并验证通过）**：用户选择直接删除
`.venv\lib\site-packages\westata-0.6.15.dist-info`（删除前已备份到
`%TEMP%\westata-0.6.15.dist-info.bak_20261206044708`）。

修复后实测：

```
version('westata')  = 0.6.24
winner              = D:\myCodeProject\statapy\src\westata.egg-info
westata.__version__ = 0.6.24
westata 来自        = src\westata\__init__.py
```

回归验证：

| 检查 | 结果 |
|---|---|
| `pytest tests/test_version_consistency.py -q` | **2 passed**（原为 1 failed / 1 passed） |
| `pytest tests/test_version_consistency.py tests/test_packaging_hygiene.py -q` | 9 passed, 3 skipped（跳过项与修复前一致，属预期） |
| `python -m pip check` | No broken requirements found |
| `.pth` 挂载 | 正常：`westata_src.pth` 与 `__editable__.westata-0.6.15.pth` 均指向 `src`，`sys.path` 中的 `src` 未受影响 |

> 说明：`.pth` 文件名仍带 `0.6.15`，但其内容是指向 `src` 的路径，与包版本无关，
> 重跑 editable 安装时会自然更新。不影响导入，也不影响 `__version__`。

## 7. 未验证项（skipped，22 条，不计入通过）

| 文件 | 数量 | 跳过原因 |
|---|---|---|
| `tests/test_rdbandwidth_helpers.py` | 5 | `rdrobust_senate.dta` 不在本机；需设 `WESTATA_DATA_DIR` 指向 Stata 参考 `.dta` 目录 |
| `tests/test_rdrobust_covs.py` | 6 | 同上 |
| `tests/test_rdrobust_bandwidth_gap.py` | 4 | 同上 |
| `tests/test_rdrobust_bw_inputs.py` | 3 | 同上 |
| `tests/test_packaging_hygiene.py` | 3 | `setup.cfg` / `setup.py` / `.gitattributes` 不存在（项目已不提供这些文件，属预期跳过） |
| `tests/test_xtpoisson_normal_predict.py` | 1 | 该参数化组合被标注为「不属于支持场景」 |

> 风险提示：rdrobust 系列的 **18 条 Stata 对照校验长期处于未验证状态**，只要 `WESTATA_DATA_DIR`
> 不配置就一直不会跑。这与「能完整复现 Stata 结果」的核心目标直接相关，建议尽快补齐该数据目录。

## 8. 与上一次每日报告的差异

**无基线。** 这是本工作区的第一份每日报告：`evidence/` 下没有任何历史 `daily_test_*.md`，
也不存在 `tests/daily_regression_status.log`。因此：

- 新增失败：无法判定（无上次快照），记为「首次记录到的失败：1 条（版本一致性）」；
- 已修复：无法判定。

从本次开始建立基线，下次可按 HEAD 对比新增失败 / 已修复。

## 9. 执行过程说明

- 本次耗时 44:16，落在 error.md #30 记录的 9～46 分钟正常波动区间内；
- 全程用 `Get-Process -Id 38888` 观测 **`.venv` python 子进程**的 CPU 累计时间判断进度
  （6s → 191s → 664s → 1255s → 1786s → 2310s 单调增长），未依据「无输出」判断卡死；
- 输出经 `Tee-Object` 落盘后再读，未使用 `| Select-Object` 之类会截断的管道。
