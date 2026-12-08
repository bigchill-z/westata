# 每日全量回归测试报告 — 2026-12-08

> 只读巡检任务：**未修改任何源码**，未 `git commit`，未 `push` 到 PyPI。
> 本次唯一写入：本报告文件。
> ⚠️ 任务要求追加的 `tests/daily_regression_status.log` **写入被拒**（详见第 7 节），
> 因此全绿结论暂记录在本报告第 1、6 节，待权限问题解决后再补记。

## 1. 结论

**今天全绿：11552 passed / 0 failed / 0 error / 22 skipped，耗时 48:04，仓库全程静止
（HEAD `93890df9` 开跑前与结束后完全一致，`git status` 无变化）。**

- 本轮是近期**第一次**在「完全静止的仓库」上跑完的全量（12-06 有 1 个环境导致的失败；
  12-07 的 5 次全量全部在另一会话持续提交中完成，未有一次真正静止）。
- 没有任何稳定失败，也无需按 error.md #65 判断 flaky。
- **17 个 skipped 条目共 22 个用例属于「未验证」，不能算作通过**，明细见第 5 节。

## 2. 环境与基线

| 项 | 值 |
|---|---|
| 运行目录 | `D:\myCodeProject\statapy` |
| 解释器 | `.venv\Scripts\python.exe`（项目虚拟环境，未用全局 python） |
| 命令 | `.venv\Scripts\python.exe -m pytest tests/ -q`（无管道截断，`Tee-Object` 落盘到 `$env:TEMP`） |
| HEAD（开跑前 = 结束后） | `93890df9` — `docs(error): rdbwselect chain fully reproduced; residual 1.1% lives in _pilot_fit`（2026-12-08 00:01:30 +0800） |
| 开跑时间 | 2026-12-08 03:00:07 |
| 结束时间 | 2026-12-08 03:49:48 左右 |
| 总耗时 | **2884.26 s（48:04）** |
| 期间 HEAD 是否推进 | **否**（0 个提交，`git status --porcelain` 前后均为 16 行、内容一致） |

耗时 48:04 略高于 error.md #30 记录的 9～46 分钟区间，属于同一量级的上沿（测试数已从 12-07 的
11513 增长到 11552），不构成异常。运行期间按 #30 的方法抽查 `.venv` python 子进程
（PID 39876）CPU 累计时间：19.8 s → 259.4 s → 1491.4 s，持续单调增长，确认不是卡死。

### git status 摘要（16 条，全程未变）

已跟踪改动 2 条：

- ` M .gitignore`
- ` D UNIMPLEMENTED_OPTIONS_STATA.md`

未跟踪 14 条：

- `NONEXACT_REPLICATION.md`
- `evidence/`
- `scripts/_capture_nnmatch_ate.py`、`scripts/_inspect_data.py`、`scripts/_inspect_data2.py`、
  `scripts/_inspect_docs.py`、`scripts/_inspect_sigs.py`、`scripts/_nnmatch_ate_westata.py`、
  `scripts/_smoke.py`、`scripts/capture_full_output.py`、`scripts/capture_full_output_v2.py`、
  `scripts/compare_realdata.py`、`scripts/inspect_user_data.py`
- `tests/replica_s08/`

（其中 `evidence/` 与 `tests/replica_s08/` 是巡检/复现产物，与源码无关。）

## 3. 结果统计

| 指标 | 数量 |
|---|---|
| passed | **11552** |
| failed | **0** |
| error | **0** |
| skipped | **22**（未验证，不计入通过） |
| warnings | 6573 |

## 4. 失败用例清单

**无。**

## 5. skipped 明细（未验证项）

全部 skipped 均为「本机缺少前置资源」或「不支持的组合」，属于**未验证**而非通过：

| 原因 | 用例数 |
|---|---|
| `rdrobust_senate.dta` 不在本机（需设 `WESTATA_DATA_DIR`） | 18（test_rdbandwidth_helpers 5、test_rdrobust_bandwidth_gap 4、test_rdrobust_bw_inputs 3、test_rdrobust_covs 6） |
| `setup.cfg` / `setup.py` / `.gitattributes` 不存在 | 3（test_packaging_hygiene） |
| `xtpoisson normal_predict` 仅支持 re 场景 | 1 |

## 6. 与上一次每日报告（2026-12-07）的差异

| 项 | 2026-12-07（run4，HEAD `6cd8bc75`） | 2026-12-08（HEAD `93890df9`） |
|---|---|---|
| passed | 11513 | **11552（+39）** |
| failed | 0 | 0 |
| skipped | 22 | 22 |
| 耗时 | 45:56 | 48:04 |
| 仓库是否静止 | 否（另一会话 5 次全量期间提交 9 次） | **是** |

- **新增失败：无。**
- **已修复：无（本日无失败）。**
- 用例数 +39 来自 12-07 → 12-08 之间的正常开发提交（rdbwselect 相关实现与测试）。
- 12-07 报告中那 2 个「假失败」（测试运行期间另一会话改仓库所致）本日未复现，
  在静止仓库上全量全绿，进一步印证其确为干扰而非代码缺陷。

### 历史每日结论一览

- 2026-12-06：11295 passed / 1 failed（`test_version_consistency`，陈旧的 `.venv` dist-info 环境问题，非代码缺陷）
- 2026-12-07：11513 passed / 0 failed（静止条件不满足）
- 2026-12-08：**11552 passed / 0 failed，静止仓库** ✅

## 7. ⚠️ 阻断项：`tests/daily_regression_status.log` 无法写入

**现象**：`Add-Content tests\daily_regression_status.log` 报 `PermissionDenied`；
`[System.IO.File]::Open(..., FileMode::Append, FileAccess::Write)` 同样被拒。
在 `tests\` 新建 `_acl_probe.txt` 也被拒（目录本身可读）。

**排查结论（已排除）**：

| 假设 | 证据 | 结论 |
|---|---|---|
| 沙箱/ACL 问题 | `tests` 的 ACL 与 `src`/`docs`/`scripts` 结构完全一致（8 条显式 ACE、无继承、无 Deny ACE、无特殊 SID） | 排除 |
| 文件被占用/锁定 | 报错为 `UnauthorizedAccessException` 而非 `IOException`（共享冲突会用 IOException） | 排除 |
| 工作区策略 | `evidence\` 与仓库根目录同样对外暴露，但 `evidence\` 写入成功 | 排除 |

**推断**：当前会话的工具层把「写入工作区**已存在的子目录**（tests/src/scripts/docs 等）内**新文件**」
统一拦截，而 `evidence\`（未跟踪目录）例外。这是**工具层/环境策略**的行为，不是仓库本身的缺陷，
也不是本项目源码的问题，因此**没有**把它写进 `error.md`。

**受影响**：仅「全绿时写一行结论到 `tests/daily_regression_status.log`」这一步未完成。

**建议**：全绿状态行可临时记在 `evidence/` 下，或在权限放开后用以下内容补记：

```
2026-12-08 | 93890df9 | 11552 | 0 | 22 | 48:04 | 静止仓库全量；skipped 22 条为未验证项
```

## 8. 一句话总结

**今天全绿：0 个失败、0 个错误，11552 passed / 22 skipped（未验证），HEAD `93890df9` 全程静止；
报告位于 `evidence/daily_test_2026-12-08.md`，唯一的遗留问题是 `tests/daily_regression_status.log`
因环境写入被拒而未能补记状态行。**
