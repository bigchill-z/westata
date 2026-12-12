"""Append this session's GARCH lessons to error.md (idempotent: skips if already present)."""

from __future__ import annotations

import io

PATH = "error.md"
MARKER = "## arch / GARCH 精确复刻：五个把自己带沟里的坑"

SECTION = """
---

## arch / GARCH 精确复刻：五个把自己带沟里的坑（2026-12-12）

背景：Stata 的 `arch y, arch(1) garch(1)` 在 westata 上参数差 `1.07e-02`、SE 差 `2.78e-01`。
根因不是优化器，是 **Stata 与 `arch` 包写的是两条不同的方差递推**。以下是修的过程中真正
浪费时间的几件事，按踩到的顺序排。

### 1. `e(b)` 的列顺序不能按位置假定

Stata 的 `arch` 给出 `e(b)` 列名 `[_cons, L.arch, L.garch, _cons]`，其中**最后一个 `_cons`
才是 omega**（方差方程常数），`L.arch` 是 alpha、`L.garch` 是 beta。按 `[mu, omega,
alpha, beta]` 的位置读，会把 omega 当 alpha，得出"参数差 7 倍"的假结论，并连续误导三次。

**规则**：对齐 Stata 与 westata 的参数时**逐名字映射**，不按位置；验证脚本必须打印
`pairing`，否则结果不可信。

### 2. `h_1` 不是 `e(archi)`，而是 `omega + (alpha + beta) * e(archi)`

`e(archi) = mean((y - mu)^2)` 只是预样本方差本身；递推第一期的条件是
`h_1 = omega + (arch + garch) * e(archi)`。把 `e(archi)` 直接当 `h_1` 传进去，整条 h 序列
偏移，似然差 `1.0e-04`，且搜索会停在 Stata 根本不经过的点上。

### 3. `e(archi)` 依赖 `mu`，必须随参数重算

`e(archi) = mean((y - mu)^2)` 里有 `mu`。一次性固定在起点，等于优化一个 `mu` 参与但预样本
不动的错误目标。每次求值都重算，才与 Stata 的似然一致（实测在 Stata 的 `e(b)` 上可逐位
复现 `e(ll)`）。

### 4. 不可行方差序列：既不能替换成常数，也不能返回 `nan`

- **替换成常数**（如 `bad_value=1.0`）：优化器发现越界区"能拿到分"，于是走进去，停在
  `beta = 1.01`、`ll = -1726` 这种表面上更优、实际不可行的点。
- **返回 `nan`**：BFGS 第一次线搜索跨过边界就拿到 `nan`，第 1 次迭代即放弃（实测）。
- **正确做法**：返回足够大的有限罚值（如 `1e10`），并让越界处梯度指向可行域（如 `-1e6`）。

### 5. `omega` 要用 `exp(.)` 参数化

直接在原始空间估计 `omega` 会走到负值区；Stata 的 ML 用对数化保证正性。换成
`omega = exp(w)` 后，同一份数据从"跑到 beta 越界"变成"落到 Stata 的点"。SE 要再用 delta
法乘 `exp(w)` 换回 omega 自身尺度——不做这一步，omega 的 SE 会差 16 倍（参考序列上
`0.5611` vs Stata 的 `0.03265`）。

### 6. 诊断脚本本身会骗人

本轮多次出现"同一参数点两次算出不同的 ll"，原因都是诊断脚本自己在算（手抄公式、手填
index、手算 `exp`），而库函数是对的。对策：写 `_crosscheck_ll.py`，用独立手写的递推与库
函数同时求值，不一致立即中止，不报告任何数字。

### 7. 不可识别数据上不要强行对齐

`tests/test_arch_failure_signalling.py` 的 800 点 fixture 方差恒为 0.176，GARCH 参数不可
识别。Stata 停在 `beta = -0.52`，westata 停在 `beta = 0.64`，westata 的 ll 高 0.99。两者
都能在对方的似然面上复现对方的 `e(ll)`（`8.6e-10`），说明差异是停机点而非公式。测试改为
记录这个事实，而不是放宽断言或造数据凑过去。

### 结果

| 数据 | 参数最大相对差 | SE 最大相对差 | ll 差 |
|---|---|---|---|
| `arch_reference.dta`（600 obs，GARCH 真动态） | `1.88e-05` | `3.75e-06` | `+3.83e-10` |
| `arch_homoskedastic.dta`（1200 obs，无波动动态） | `6.46e-04` | `5.94e-04` | `+3.33e-07` |

修复前分别为 `1.07e-02` / `2.78e-01`（参数 / SE）。
"""


def main() -> None:
    with io.open(PATH, encoding="utf-8") as handle:
        text = handle.read()
    if MARKER in text:
        print("already present, nothing appended")
        return
    with io.open(PATH, "a", encoding="utf-8", newline="\n") as handle:
        handle.write(SECTION)
    print("appended %d chars" % len(SECTION))


if __name__ == "__main__":
    main()
