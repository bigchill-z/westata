# 每日全量回归测试报告 — 2026-12-07

> 只读巡检任务：未修改任何源码，未 `git commit`，未 `push` 到 PyPI。
> 写入的文件：本报告、`evidence/_daily_pytest_raw{,2,3,4,5}_2026-12-07.log`（原始输出）、
> `evidence/_daily_monitor_2026-12-07.log`（CPU 采样）、`evidence/_daily_run2_meta_2026-12-07.txt`。

## 1. 结论

**今天全绿，但需要限定条件：本轮 5 次全量里没有任何「稳定失败」，2 次失败全部是
「测试运行期间另一个会话改了仓库」造成的假失败，已逐一按 error.md #65 重跑证伪。**

- **最新一次全量（run4，HEAD `6cd8bc75`）：11513 passed / 0 failed / 22 skipped，耗时 45:56。**
- run2（HEAD `23b3cd7f`）：11507 passed / 0 failed / 22 skipped —— 同样全绿。
- run1、run3、run5 各出现 1 个失败，全部**在失败用例单独重跑时通过**（详见第 5 节），
  根因是另一会话在全量运行期间提交了实现/版本号，与本次巡检无关。
- 测试数量从 11316 → 11529 持续增长，是因为另一会话在同期持续提交新测试（见第 6 节）。

**报告路径：`evidence/daily_test_2026-12-07.md`**

> ⚠️ 重要限制：本次巡检期间另一个会话**全程活跃**（5 次全量期间 HEAD 从 `95716c97`
> 一路推进到 `b4e7a17a`，共 9 个提交）。因此**没有任何一次全量运行是在完全静止的仓库上完成的**。
> 每条结论都标注了它对应的 HEAD 与是否被中途改动影响。

## 2. 环境与基线

| 项 | 值 |
|---|---|
| 运行目录 | `D:\myCodeProject\statapy` |
| 解释器 | `.venv\Scripts\python.exe`（Python 3.10.11，项目虚拟环境，未用全局 python） |
| 命令 | `.venv\Scripts\python.exe -m pytest tests/ -q` |
| 起始 HEAD | `95716c97`（03:00:47 第一次启动时） |
| 结束 HEAD | `b4e7a17a`（07:35 收尾时） |
| 期间 HEAD 推进 | 9 个提交 |
| 单次耗时 | 45:45 ～ 46:05（5 次全部落在 error.md #30 的 9～46 分钟区间上沿） |

### git status 摘要（开跑前，21 条；跑完后 26 条，增量全部来自另一会话）

已跟踪改动 3 条：

- ` M .gitignore`
- ` D UNIMPLEMENTED_OPTIONS_STATA.md`
- ` M src/westata/estimators/rdrbounds.py`

未跟踪 18 条，含 `?? evidence/`、`?? NONEXACT_REPLICATION.md`、`?? tests/replica_s08/`、
`scripts/_*.py` / `scripts/capture_full_output*.py` 等一次性探针脚本。

> 说明：仓库里长期存在大量未跟踪的临时脚本，属于遗留工作物；本次巡检按要求**未清理**。
> 跑完后 `dirty` 计数从 21 涨到 26，新增的 5 条均为另一会话的产物（`tests/test_rd_dropmissing_is_message_only.py`、
> `tests/test_rdrobust_covariates.py` 等），不是本次巡检写入。

## 3. 五次全量结果一览

| # | 起始 HEAD | 结束 HEAD | passed | failed | skipped | 耗时 | 期间仓库是否变动 | 判定 |
|---|---|---|---|---|---|---|---|---|
| run1 | `95716c97` | `3c7f40ad` | 11505 | **1** | 22 | 46:05 | 是（3 个提交 + 工作树改动） | 假失败 |
| run2 | `23b3cd7f` | `baf411e4` | 11507 | 0 | 22 | 45:46 | 是（2 个提交） | **全绿** |
| run3 | `71ffc9d5` | `6cd8bc75` | 11512 | **1** | 22 | 45:45 | 是（2 个提交） | 假失败 |
| run4 | `6cd8bc75` | `7aa1a6f2` | **11513** | **0** | 22 | 45:56 | 是（1 个提交） | **全绿（最可信）** |
| run5 | `7aa1a6f2` | `b4e7a17a` | 11516 | **1** | 22 | 46:00 | 是（3 个提交） | 假失败 |

**口径区分**：`skipped` 的 22 条**不计入通过**，它们是**未验证**项（见第 7 节）。

**为什么跑了 5 次**：第 1 次全量在 03:00 启动，跑完才发现另一会话在运行期间提交了
`feat: implement fmpval`，导致 pytest 收集到的是「旧测试 + 新实现」的错配组合。
之后每次想拿一份干净结果，另一会话都在 46 分钟窗口内又提交了 1～3 次。
这是本次巡检最核心的发现，已写入 error.md #516。

## 4. 原始日志

| 文件 | 对应运行 |
|---|---|
| `evidence/_daily_pytest_raw_2026-12-07.log` | run1 |
| `evidence/_daily_pytest_raw2_2026-12-07.log` | run2 |
| `evidence/_daily_pytest_raw3_2026-12-07.log` | run3 |
| `evidence/_daily_pytest_raw4_2026-12-07.log` | run4 |
| `evidence/_daily_pytest_raw5_2026-12-07.log` | run5 |
| `evidence/_daily_monitor_2026-12-07.log` | run1 的每 2 分钟 CPU 采样 |

## 5. 失败用例清单（全部为假失败，已证伪）

### 5.1 run1 — `tests/test_rd_options_contract.py::test_rdrbounds_refuses_what_it_cannot_honour[fmpval-True]`

**断言信息**：`Failed: DID NOT RAISE NotImplementedError`（`tests\test_rd_options_contract.py:138`）

**根因（已实测确认，非推测）**：

- pytest 在 **03:00:47** 启动，`import westata` 时加载的是 `95716c97` 版 `rdrbounds.py`，
  其中第 121-124 行明确 `if fmpval: raise NotImplementedError(...)`。
- 另一会话在 **03:14:17** 提交 `be34e3b1 feat: implement fmpval`，把 `rdrbounds.py` 改成真正实现 `fmpval`。
- 同一次提交**同时改写**了 `tests/test_rd_options_contract.py`（该文件 mtime = 03:18:54），
  把「`fmpval` 必须 raise」的测试整段删掉，换成了 `test_rdrbounds_fmpval_adds_a_second_row_without_changing_the_first`。
- 但 pytest 在收集阶段（03:00 左右）已经读取了**旧版测试文件**，于是执行的是「旧断言 + 新实现」，
  必然 `DID NOT RAISE`。

**flaky 判定（按 error.md #65）**：单独重跑 `tests/test_rd_options_contract.py` **3 次，3 次全过**
（37 passed，各约 25.6 s）。**不是稳定失败，是运行期间被并发改动导致的假失败。**

### 5.2 run3 — `tests/test_version_consistency.py::test_runtime_version_matches_pyproject`

**断言信息**：`westata.__version__` 与 `pyproject.toml` 的 version 不一致（`tests\test_version_consistency.py:36`）

**根因**：

- run3 在 05:04:52 启动时，`pyproject.toml` 是 `0.7.1`，pytest 进程已 `import westata`（读到 0.7.1）。
- 另一会话在 **05:42:03** 提交 `6cd8bc75 release: 0.7.2`，把 `pyproject.toml` 改成 `0.7.2`。
- 该测试在运行末尾读取 `pyproject.toml`（**磁盘上的最新内容**），与进程内早已导入的
  `__version__ = 0.7.1` 比较，于是失败。这是**同一进程内前后读到的仓库状态不一致**，
  不是版本号真的漂移。

**flaky 判定**：run3 结束后立即重跑 `tests/test_version_consistency.py` → **2 passed**。

**与 2026-12-06 报告的区别**：昨天的同类失败是**陈旧的 `.venv` dist-info 压制 egg-info**（环境问题，
已删除 `westata-0.6.15.dist-info` 修复）。今天的元数据是**一致的**：

```
pyproject.toml        version = "0.7.2"
src/westata.egg-info  Version: 0.7.2
runtime               westata.__version__ = 0.7.2
.venv site-packages   westata-0.7.1.dist-info（仅此一份，运行期间被 0.7.2 提交超越）
```

昨天修的根因没有复发；今天纯粹是运行期间版本号被提升。

### 5.3 run5 — `tests/test_rd_options_contract.py::test_rdrandinf_refuses_what_it_cannot_honour[dropmissing-True]`

**断言信息**：`Failed: DID NOT RAISE NotImplementedError`（`tests\test_rd_options_contract.py:82`）

**根因**：与 5.1 完全同型，但方向相反。

- run5 在 06:47:54 启动，收集到的旧版测试仍认为 `rdrandinf(dropmissing=True)` 必须 raise。
- 另一会话在 **06:54:46** 提交 `ca7b6850 feat: dropmissing on rdrandinf`，实现该选项并**同时改写**
  了同一个测试文件（该文件 mtime = 06:54:08），把 `dropmissing` 从「必须 raise」清单移除。
- pytest 执行的是收集阶段读到的旧断言 → `DID NOT RAISE`。

**flaky 判定**：重跑 `tests/test_rd_options_contract.py` → **37 passed**。

> 注意：pytest 的输出里显示的函数名是 `test_rdrandinf_refuses_firststage_without_a_fuzzy_tsls`，
> 这是**旧测试文件被另一会话改写后的新函数名混进了 traceback 展示**的产物；
> 真实失败的用例 id 以 summary 行 `[dropmissing-True]` 为准。

### 5.4 小结

| run | 失败用例 | 重跑结果 | 性质 |
|---|---|---|---|
| run1 | `test_rdrbounds_refuses_what_it_cannot_honour[fmpval-True]` | 37 passed ×3 | 运行期并发改动 |
| run3 | `test_runtime_version_matches_pyproject` | 2 passed | 运行期版本号提升 |
| run5 | `test_rdrandinf_refuses_what_it_cannot_honour[dropmissing-True]` | 37 passed | 运行期并发改动 |

**三次失败全部指向同一个结构性原因，没有一次是产品代码缺陷。**

## 6. 期间新增测试的补跑验证（未包含在上述全量里）

因为每次全量的收集集都落后于磁盘，另跑了几组**针对运行期间新增/改写测试**的补验：

| 时间 | 命令范围 | 结果 | 覆盖的提交 |
|---|---|---|---|
| 03:58 | `test_rdrbounds_fmpval.py` + `test_rd_options_contract.py` | 42 passed | `be34e3b1`(fmpval)、`23b3cd7f` |
| 04:55 | 上述 + `test_rdrobust_tau_bc.py`、`test_rdms_stata_parity.py`、`test_rdmulti_stata_parity.py`、`test_rdrobust_bias_bandwidth_refused.py`、`test_rdrobust_deriv_scalepar.py` | 87 passed | `518094fa`(tau_bc)、`baf411e4` |
| 05:04 | 上述 + `test_rdmc_per_cutoff_options.py` | 91 passed | `71ffc9d5`(hvar/bvar) |
| 06:47 | `test_rdrobust_vce.py`、`test_rdrobust.py`、`test_rdmulti_stata_parity.py`、`test_rdrobust_gap_is_bandwidth_and_variance.py`、`test_rdrobust_level.py` | 53 passed | `7aa1a6f2`(vce(nn k)) |
| 07:36 | `test_rd_dropmissing_is_message_only.py`、`test_rd_options_contract.py`、`test_rdrobust_covariates.py`、`test_rdrobust_vce.py` | 65 passed | `ca7b6850`、`965e6790`、`b4e7a17a` |

**合计 338 个（含重复计数）针对性用例，全部通过。**

## 7. 未验证项（skipped 22 条，不计入通过）

| 文件 | 数量 | 跳过原因 |
|---|---|---|
| `tests/test_rdbandwidth_helpers.py` | 5 | `rdrobust_senate.dta` 不在本机；需设 `WESTATA_DATA_DIR` |
| `tests/test_rdrobust_covs.py` | 6 | 同上 |
| `tests/test_rdrobust_bandwidth_gap.py` | 4 | 同上 |
| `tests/test_rdrobust_bw_inputs.py` | 3 | 同上 |
| `tests/test_packaging_hygiene.py` | 3 | `setup.cfg` / `setup.py` / `.gitattributes` 不存在（项目已不提供，预期跳过） |
| `tests/test_xtpoisson_normal_predict.py` | 1 | 该参数组合被标注为「不属于支持场景」 |

> **风险提示（连续第二天）**：rdrobust 系列的 **18 条 Stata 对照校验长期处于未验证状态**，
> 只要 `WESTATA_DATA_DIR` 不配置就一直不会跑。这与「能完整复现 Stata 结果」的核心目标直接相关。
> 而 `rdrobust` 正是今天另一会话改动最频繁的模块（tau_bc、covs、vce(nn k)、hvar/bvar），
> **改动最密集的地方恰好是验证覆盖最薄弱的地方**。

## 8. 与上一次每日报告的差异

| 对比项 | 2026-12-06 | 2026-12-07 | 变化 |
|---|---|---|---|
| HEAD | `d4879c82` | `95716c97` → `b4e7a17a` | 大幅前进 |
| passed | 11295 | 11513（run4） | **+218** |
| failed | 1（稳定） | 0（run2/run4）；3 次为假失败 | **稳定失败已清零** |
| skipped | 22 | 22 | 持平 |
| 耗时 | 44:16 | 45:45～46:05 | 略增（测试变多） |

**新增失败**：无。

**已修复**：

- 昨天的稳定失败 `test_version_consistency` 的**环境根因**（陈旧 `.venv` dist-info）确认未复发。
- 昨天报告时存在的 `rdrbounds` 拒绝 `fmpval`、`rdwinselect` 拒绝 `dropmissing`、`rdrobust` 无
  `tau_bc`、无 `vce(nn k)`、无 `hvar/bvar` 等**功能缺口**，今天已由另一会话逐项实现，
  对应测试均已补齐并通过（第 6 节）。

**新增假失败模式**：昨天只有「环境陈旧」一种失败来源；今天出现「全量运行期间仓库被改动」
这一新来源，且 5 次里命中 3 次。已写入 error.md #516。

## 9. 执行过程说明（按 error.md #26、#30 执行）

- **#26（不要每轮都跑全量）**：本次是**定时巡检任务**，全量是任务本身的要求，不违反该条。
  但为避免无谓等待，run2–run5 之间用 `Get-Process` 与 `git log` 确认仓库是否静止，
  而非盲目连跑。
- **#30（耗时会波动，不能当卡死）**：全程用 **`.venv` 内的 python 子进程**（run1 = pid 8508，
  后续 run 各自的新 pid）的 `CPU` 累计时间判断进度，**没有看外层 pwsh 进程**（其 CPU 恒为 0）。
  run1 采样（每 2 分钟，见 `_daily_monitor_2026-12-07.log`）：

  ```
  03:09:24 cpu_s=491    03:17:24 cpu_s=1039   03:29:24 cpu_s=1743
  03:11:24 cpu_s=691    03:19:24 cpu_s=1157   03:37:24 cpu_s=2208
  03:13:24 cpu_s=805    03:27:24 cpu_s=1626   03:47:24 EXITED
  ```

  单调增长，从未出现停滞，因此全程未误判卡死、未中途杀掉运行。
- **输出未被截断**：全部用 `*>` 重定向到文件后读文件，**未使用** `| Select-Object` 之类会截断的管道。
- **只读**：未修改任何源码、未 `git commit`、未 `push`。第 2 节 `git status` 的增量均来自另一会话。

## 10. 建议

1. **给每日巡检加一道「归因门」**：全量前后各记录一次 `git rev-parse HEAD`，若不一致，
   该次结果标记为「不可归因」，不要直接下「有失败」的结论。本次若只看 run1/3/5 的 summary 行，
   会得出「今天 3 个失败」的错误结论。
2. **补 `WESTATA_DATA_DIR`**：18 条 rdrobust Stata 对照校验已连续两天未验证，而该模块是当前改动热点。
3. **考虑把这类「运行期被改」的用例排除在巡检结论之外**：例如巡检前先 `git stash` 另一会话的改动，
   或用一个独立的 `git worktree` 快照跑全量，从根上消除并发干扰。
