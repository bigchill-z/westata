# 每日全量回归测试报告 — 2026-12-09

> **本次不是全绿**：1 个稳定失败（`test_version_consistency`），已判定为**环境元数据陈旧**，
> 非代码回归、非 flaky。只读巡检任务：**未修改任何源码**，未 `git commit`，未 `push` 到 PyPI。
> 本次唯一持久写入：本报告文件 + `error.md` 一条通用提醒（临时探针脚本已删除）。

## 1. 结论（重要：有新的稳定失败）

**今天不是全绿：1 failed / 11578 passed / 22 skipped（未验证）/ 0 error，耗时 48:45。**

稳定失败：`tests/test_version_consistency.py::test_runtime_version_matches_pyproject`
—— `westata.__version__ = '0.7.2'`，`pyproject.toml` 声明 `'0.7.4'`。
单独重跑 3 次**全部失败**，确认不是 flaky。根因是 `.venv` 里新旧两份分发元数据并存，
旧的 `site-packages/westata-0.7.2.dist-info` 在 `sys.path` 上先命中（error.md #66 的同一机制）。
**这是环境状态问题，不是代码缺陷，也不是本次 HEAD `8ab6695e` 引入的回归**；
按只读任务约束**未执行** `pip install -e .` 等任何修复动作。

## 2. 环境与基线

| 项 | 值 |
|---|---|
| 运行目录 | `D:\myCodeProject\statapy` |
| 解释器 | `.venv\Scripts\python.exe`（项目虚拟环境，未用全局 python） |
| 命令 | `.venv\Scripts\python.exe -m pytest tests/ -q`（无管道截断，`Tee-Object` 落盘到 `$env:TEMP`） |
| HEAD（开跑前 = 结束后） | `8ab6695e` — `release 0.7.4: RD masspoints(adjust) pilot and Stata-style rdplot/rdrobust tables`（2026-12-09 00:34:32 +0800） |
| 开跑时间 | 2026-12-09 03:01:27 |
| 结束时间 | 2026-12-09 03:50:15 |
| 总耗时 | **2925.06 s（48:45）** |
| 期间 HEAD 是否推进 | **否**（开跑前、运行中、结束后均为 `8ab6695e`） |

耗时 48:45 与 error.md #30 记录的 9～46 分钟区间上沿同量级（用例数已从 11552 增至 11601），
不构成异常。按 #30 的方法抽查 CPU：`.venv` 启动的解释器子进程（PID 43964）CPU 累计时间
19.5 s → 163.8 s → 488.5 s → 2335.3 s，单调增长，确认全程在跑而非卡死；
外层 venv 重定向器（PID 30448）CPU 恒为 0.015 s，符合 #30「不要看外层进程」的说明。

### git status 摘要（开跑前 = 结束后，1 条）

- `?? tests/replica_s08/`（此前巡检/复现产物，与源码无关）

仓库在**近乎静止**状态下运行：无任何已跟踪文件改动，HEAD 全程未变。
因此本次结果**可归因**于当前磁盘上的代码（对照 error.md 中「运行期间仓库在动」的假失败判据）。

## 3. 结果统计

| 指标 | 数量 |
|---|---|
| passed | **11578** |
| failed | **1** |
| error | **0** |
| skipped | **22**（未验证，不计入通过） |
| warnings | 6573 |
| pytest 退出码 | 1 |

## 4. 失败用例清单

| # | 用例 | 断言信息 | 单独重跑 | 判定 |
|---|---|---|---|---|
| 1 | `tests/test_version_consistency.py::test_runtime_version_matches_pyproject` | `AssertionError: assert '0.7.2' == '0.7.4'`，位置 `tests/test_version_consistency.py:36` | 3/3 失败（非 flaky） | **稳定失败；环境元数据陈旧，非代码缺陷** |

### 根因（实测，未修复）

```
runtime: 0.7.2
dist: 0.7.2 | path: .venv\lib\site-packages\westata-0.7.2.dist-info
dist: 0.7.4 | path: src\westata.egg-info
```

`westata.__version__` 经 `importlib.metadata` 读取已安装分发版本；`sys.path` 上
`site-packages` 的 0.7.2 dist-info 先于 `src/westata.egg-info`（0.7.4）被命中。
HEAD `8ab6695e` 把 `pyproject.toml` 升到 0.7.4 但未同步刷新 `.venv` 元数据，
与 error.md #66（`__version__` 读已安装元数据、可能有多份）完全同源；
也与 2026-12-06 每日报告里的那次失败同源（当时是 0.6.15 vs 0.6.24）。
**未修改环境、未改源码**（只读巡检约束）；如后续要消除该失败，应在有写权限的会话中
刷新 editable 安装元数据并确认 `distributions()` 只剩一份权威来源，详见 error.md #66。

## 5. skipped 明细（未验证项，共 22）

| 原因 | 用例数 |
|---|---|
| `rdrobust_senate.dta` 不在本机（需设 `WESTATA_DATA_DIR`） | 18（test_rdbandwidth_helpers 5、test_rdrobust_bandwidth_gap 4、test_rdrobust_bw_inputs 3、test_rdrobust_covs 6） |
| `setup.cfg` / `setup.py` / `.gitattributes` 不存在（test_packaging_hygiene） | 3 |
| `xtpoisson normal_predict` 仅支持 re 场景 | 1 |

这 22 条属于**未验证**，不能算作通过。

## 6. 与上一次每日报告（2026-12-08）的差异

| 项 | 2026-12-08（HEAD `93890df9`） | 2026-12-09（HEAD `8ab6695e`） | 变化 |
|---|---|---|---|
| passed | 11552 | 11578 | **+26** |
| failed | 0 | 1 | **+1（版本一致性，环境问题）** |
| error | 0 | 0 | 0 |
| skipped | 22 | 22 | 0 |
| 耗时 | 48:04 | 48:45 | +0:41 |
| 仓库是否静止 | 是 | 是 | — |

- **新增失败**：1 个 — `test_runtime_version_matches_pyproject`（环境元数据陈旧，
  与 12-06 那次同源；12-07、12-08 期间元数据恰好一致故未出现）。
- **已修复**：无（本日无其他失败）。
- 用例数 +26 来自 12-08 → 12-09 之间的 9 个正常开发提交（rdbwselect 修复、rdplot/rdmulti、
  VAR API hardening、0.7.3/0.7.4 发版等），详见 `git log 93890df9..8ab6695e`。
- 无「假失败」：HEAD 前后一致，失败用例与仓库变动无关。

### 历史每日结论一览

- 2026-12-06：11295 passed / **1 failed**（`test_version_consistency`，陈旧的 dist-info 环境问题）
- 2026-12-07：11513 passed / 0 failed（仓库不静止，5 次全量中 2 次全绿）
- 2026-12-08：11552 passed / 0 failed（静止仓库全绿）
- 2026-12-09：**11578 passed / 1 failed（同一环境类问题再度出现）/ 22 skipped，静止仓库**

## 7. 关于 `tests/daily_regression_status.log`

按任务要求，**仅全绿时**才写状态行；本次有稳定失败，因此**未写入**该日志
（与 12-08 因权限被拒未能写入的情况不同，这次是条件不满足）。
`error.md` 的通用问题记录见本次追加的「只读巡检遇到发版后版本漂移」条。

## 8. 一句话总结

**今天不是全绿：1 个稳定失败（`test_version_consistency`，`westata.__version__=0.7.2` 与 pyproject `0.7.4` 不一致，`.venv` 陈旧元数据，非代码缺陷），11578 passed / 22 skipped（未验证），HEAD `8ab6695e` 全程静止；报告位于 `evidence/daily_test_2026-12-09.md`。**
