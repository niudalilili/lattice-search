# lattice-search

**A reproducible construction-search framework for RSA small-private-exponent attacks
(Coppersmith / Boneh–Durfee), and a measured answer to how far the classical lattice
attacks actually reach.**

**一个用于 RSA 小私钥攻击（Coppersmith / Boneh–Durfee）的可复现构造搜索框架，以及「经典格攻击到底能打多远」的实测答案。**

[![tests](https://github.com/niudalilili/lattice-search/actions/workflows/tests.yml/badge.svg)](https://github.com/niudalilili/lattice-search/actions/workflows/tests.yml)
![unit tests](https://img.shields.io/badge/unit%20tests-441-brightgreen)
![python](https://img.shields.io/badge/python-3.11%2B-blue)
![license](https://img.shields.io/badge/license-MIT-lightgrey)
![release](https://img.shields.io/github/v/release/niudalilili/lattice-search)

[English](#english) · [简体中文](#中文)

---



## English

### What this is

RSA small-`d` attacks build a lattice from shift polynomials `x^i y^j f^k e^(m-k)` and let LLL
recover the private exponent when `d < N^delta`. The hard part is *which shifts to pick* -- that
has historically been craft, not algorithm.

This repo turns it into a pipeline you can run, test and falsify:

```
construction  family_*.py        shift families S(theta), theta = (m, t)
             |
solving       lattice / det_*    monomial scaling -> integer lattice, HH condition, closed-form det
             |
backend       backends.py        FLINT (fmpz_mat.lll) first, pure-Python fallback
             |
verification  verify.py          short vectors -> polynomials -> resultant -> factors
                                 (the ONLY accepted success signal: p*q == N)
```

Three automated quality gates keep it honest: **G1** closed-form determinant vs FLINT exact
determinant, **G2** dimension convergence, **G3** an actual factorisation.

### Headline results

| Result | Value |
|---|---|
| End-to-end factorisation | **1024-bit RSA, `d <= N^0.267`, 20-dim lattice, ~50 ms** |
| Ceiling of the practical family | **delta ~= 0.267** (512-bit: 0.266; 1024-bit: 0.267) |
| Is 0.2929 reachable by a sublattice? | **No** -- the shift set is a *minimal square basis* |
| Margin as a predictor | precision **1.000**, recall **0.706** (perfect sieve, useless law) |
| Information cost of 0.2929 | **25 bits** of `p + q` high bits, *without* any trimming |

The boundary is **soft**, not sharp: `delta <= 0.245` succeeds for every seed, `0.245-0.250` is
probabilistic, `delta >= 0.250` fails for every seed.

### Quick start

```bash
git clone https://github.com/niudalilili/lattice-search.git
cd lattice-search
pip install -r requirements.txt        # or: pip install -e .
python scripts/check_env.py            # environment probe (LLL + resultant micro-benchmarks)
python -m unittest discover -s tests   # 441 tests
```

Factor a 1024-bit modulus with `d ~ N^0.265`:

```bash
python repro/e2_bd.py --family bd_sublattice --bits 1024 --delta 0.265 --m 4 --t 1
# {"family": "bd_sublattice", "m": 4, "t": 1, "bits": 1024, "delta": 0.265,
#  "dim": 20, "margin": -48.356, "reduce_seconds": 0.0497,
#  "recovered": true, "p_bits": 512, "q_bits": 512}
```

> Note the negative margin: the Howgrave-Graham condition is **sufficient, not necessary**.
> Attacks succeed well past it. This repo measures that gap instead of hiding it.

### What we found (including what did *not* work)

| Path to beat 0.267 | Outcome | Why |
|---|---|---|
| More `y`-shifts (`t >= 2`) | no change | additional rows add determinant, not information |
| Linearisation `u = xy - 1` | **worse** (0.163) | `U ~ X*Y` costs `delta*log2 N` bits per dimension |
| Sublattice trimming (drop rows) | impossible | kept rows still contain the dropped pivot columns -> `rows < cols` |
| `(u, x, y)` basis + restricted `k` | not a basis for `t >= 1` | `y`-rows spill into the mixed family `u^c x^a y^j` |
| Column elimination | impossible | every column is linearly independent |
| ILP over shifts (0-1 program) | 'select all' optimal | the canonical family is already `rows == cols` |

**The structural result**: dropping a row cannot free a column and dropping a column cannot
preserve rank, so the shift set is a **minimal square basis** -- there is no legal sublattice.
If Boneh-Durfee's 0.2929 holds, it must come from a *different family*, not a subset of this one.

### The other half: information buys delta

Knowing the high bits of `y0 = p + q` shifts the root (`y0 = y_known + z`), leaving the
polynomial shape unchanged with a smaller bound `Z = Y/2^t`:

| known bits | 0 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| measured `delta_max` | 0.2695 | 0.3080 | 0.3466 | 0.3903 | 0.4350 |

| target delta | 0.285 | **0.292** | 0.300 | 0.350 |
|---|---|---|---|---|
| bits of `p+q` needed | 20 | **25** | 32 | 70 |

So the missing 0.026 is not (only) a construction problem -- 25 bits of leakage closes it with
no sublattice at all.

### Layout

```
lattice_search/   26 modules: families, lattice, determinants, verification, records
  family_bd.py    canonical Boneh-Durfee family (+ no-e variants as negative controls)
  family_rect.py  x-shift-only baseline
  family_hm.py    Herrmann-May unravelled (implemented; NOT a lattice basis)
  family_lin.py   linearisation (negative result)
  family_trim.py  sublattice trimming (proved impossible)
  partial.py      information -> delta (known high bits of p+q)
  multivar.py     minimal k-variable Coppersmith (k <= 3)
  verify.py       short vectors -> resultant -> factors (G3)
  det_analysis.py G1: closed-form vs FLINT determinant
repro/            E1 Wiener, E2 Boneh-Durfee, E3 practical-bound runners
scripts/          environment probe, frontier scan, record rendering
tests/            441 tests (unittest, no pytest needed)
notes/            16 analyses + 15 JSONL datasets (the single source of truth)
docs/             spec, technical report, research plan, environment notes
```

Every number in this README is traceable to a row in `notes/*.jsonl`.

Code, tests and README are in English; the analysis notes under `notes/` and `docs/` are kept
verbatim in Chinese (lab notebook entries).

Start with:

- [docs/](docs/README.md) -- documentation index / 文档索引
- [docs/technical-report.md](docs/技术报告-2026-12-08.md) -- the full write-up
- [CHANGELOG.md](CHANGELOG.md) -- what is in this release
- [notes/why-not-0292.md](notes/why-not-0292.md) -- five independent reasons the ceiling is 0.267
- [notes/information-delta.md](notes/information-delta.md) -- information buys delta
- [notes/audit-2026-12-08.md](notes/audit-2026-12-08.md) -- the silent-failure audit

### Reproducing the ceiling claim

```bash
python scripts/frontier.py --bits 512 --delta 0.20 0.28 --m 2 3 4 5 6 --t 0 1
python repro/e3_practical.py --sweep --bits 1024 --deltas 0.265 0.285 --m-values 4 --t 1
```

### Honest scope

- **Not** a general-purpose crypto tool. It attacks *artificially small* private exponents;
  real keys use full-size `d` and are unaffected.
- The 0.2929 reproduction is **not** achieved; the repo explains why, with five independent
  lines of evidence rather than a parameter tweak.
- Reported margins use the conservative LLL bound; actual success is measured separately
  because the bound is sufficient, never necessary.

---



## 中文

### 这是什么

RSA 小私钥（`d` 小）攻击用移位多项式 `x^i y^j f^k e^(m-k)` 建格，再对格基做 LLL，
当 `d < N^delta` 时短向量会在真根处消失，从而恢复私钥。难的是**选哪些移位**——
这件事长期停在手艺层面，而不是算法。

本仓库把它变成一条可运行、可测试、可证伪的流水线：

```
构造层  family_*.py    移位族 S(theta)，theta = (m, t)
求解层  lattice/det_*  单项式缩放 → 整数格；HH 判据；闭式行列式
后端层  backends.py    FLINT（fmpz_mat.lll）优先，纯 Python 兜底
验证层  verify.py      短向量 → 多项式 → 结果式 → 因子
                       （唯一采信的成功信号：p*q == N）
```

三道自动化质量门保证结论可信：**G1** 闭式行列式 vs FLINT 精确行列式；**G2** 维度收敛；
**G3** 真的分解出因子。

### 核心结果

| 结论 | 数值 |
|---|---|
| 端到端分解 | **1024-bit RSA，`d <= N^0.267`，20 维格，约 50 毫秒** |
| 实用族的边界 | **delta ≈ 0.267**（512-bit：0.266；1024-bit：0.267） |
| 能用子格达到 0.2929 吗 | **不能**——该移位集是**极小的方基** |
| margin 作为判据 | precision **1.000**，recall **0.706**（完美的筛子，无效的定律） |
| 0.2929 的信息代价 | `p + q` 的 **25 个高位比特**，且**不需要任何裁剪** |

边界是**软**的：`delta <= 0.245` 每个种子都成功，`0.245–0.250` 是概率性的，
`delta >= 0.250` 每个种子都失败。

### 快速开始

```bash
git clone https://github.com/niudalilili/lattice-search.git
cd lattice-search
pip install -r requirements.txt        # 或 pip install -e .
python scripts/check_env.py            # 环境自检（LLL 与 resultant 的微小基准）
python -m unittest discover -s tests   # 441 项测试
```

分解一个 `d ~ N^0.265` 的 1024-bit 模数：

```bash
python repro/e2_bd.py --family bd_sublattice --bits 1024 --delta 0.265 --m 4 --t 1
# {"family": "bd_sublattice", "m": 4, "t": 1, "bits": 1024, "delta": 0.265,
#  "dim": 20, "margin": -48.356, "reduce_seconds": 0.0497,
#  "recovered": true, "p_bits": 512, "q_bits": 512}
```

> 注意 margin 是**负**的：Howgrave-Graham 条件是**充分不必要**。攻击能在远低于门槛处成功。
> 本仓库测量这个差值，而不是把它藏起来。

### 我们发现了什么（包括没走通的路）

| 突破 0.267 的路径 | 结果 | 原因 |
|---|---|---|
| 增加 `y`-shift（`t >= 2`） | 不变 | 多出的行只加行列式，不加信息 |
| 线性化 `u = xy - 1` | **更差**（0.163） | `U ~ X*Y`，每维多花 `delta*log2 N` 位 |
| 子格裁剪（删行） | 不可能 | 保留下来的高行仍含被删行的枢轴列 → `rows < cols` |
| `(u, x, y)` 基 + 限制 `k` | `t >= 1` 非方阵 | `y` 行散进混合族 `u^c x^a y^j` |
| 列消元 | 不可能 | 每一列都线性独立 |
| ILP（0-1 规划）选移位 | 「全选」最优 | 规范族本来就 `rows == cols` |

**结构性结论**：删行腾不出列、删列必丢秩，所以该移位集是**极小的方基**——不存在合法子格。
若 Boneh–Durfee 的 0.2929 成立，它必须来自**另一个族**，而不是本族的子集。

### 另一半：信息换 delta

知道 `y0 = p + q` 的高位等于把根平移（`y0 = y_known + z`），多项式形状不变，
只是界从 `Y` 变成 `Z = Y/2^t`：

| 已知位数 | 0 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| 实测 `delta_max` | 0.2695 | 0.3080 | 0.3466 | 0.3903 | 0.4350 |

| 目标 delta | 0.285 | **0.292** | 0.300 | 0.350 |
|---|---|---|---|---|
| 需要 `p+q` 的比特数 | 20 | **25** | 32 | 70 |

所以缺的那 0.026 不只是构造问题——**25 个比特的泄露就能补上，完全不需要子格**。

### 目录结构

```
lattice_search/   26 个模块：族、格、行列式、验证、记录
  family_bd.py    规范 BD 族（含 no-e 变体作为负对照）
  family_rect.py  仅 x-shift 的基线族
  family_hm.py    Herrmann–May unravelled（已实现，但不是格基）
  family_lin.py   线性化（负结果）
  family_trim.py  子格裁剪（已证明不可能）
  partial.py      信息 → delta（已知 p+q 高位）
  multivar.py     最小 k 变量 Coppersmith（k <= 3）
  verify.py       短向量 → 结果式 → 因子（G3）
  det_analysis.py G1：闭式 vs FLINT 行列式
repro/            E1 Wiener、E2 BD、E3 实用界的运行器
scripts/          环境自检、前沿扫描、记录渲染
tests/            441 项测试（unittest，无需 pytest）
notes/            16 份分析 + 15 个 JSONL 数据集（唯一事实源）
docs/             施工文档、技术报告、研究计划、环境部署
```

README 里的每一个数字都能追溯到 `notes/*.jsonl` 的某一行。

代码、测试与 README 用英文；`notes/` 与 `docs/` 下的分析笔记按实验室记录原样保留中文。

建议从这几份开始：

- [docs/技术报告-2026-12-08.md](docs/技术报告-2026-12-08.md) —— 完整技术报告
- [notes/why-not-0292.md](notes/why-not-0292.md) —— 上限为 0.267 的五条独立理由
- [notes/information-delta.md](notes/information-delta.md) —— 信息换 delta
- [notes/audit-2026-12-08.md](notes/audit-2026-12-08.md) —— 改变结论的「静默失败」审计

### 复现上限结论

```bash
python scripts/frontier.py --bits 512 --delta 0.20 0.28 --m 2 3 4 5 6 --t 0 1
python repro/e3_practical.py --sweep --bits 1024 --deltas 0.265 0.285 --m-values 4 --t 1
```

### 诚实的边界

- **不是**通用密码工具。它攻击的是**人为缩小**的私钥指数；真实密钥用满长度 `d`，不受影响。
- 0.2929 **没有**被复现；本仓库用五条独立证据解释为什么，而不是靠调参凑一个数字。
- 报告中的 margin 用保守的 LLL 界；实际成败单独测量，因为该界是充分条件、从不是必要条件。

---

## License / 许可

MIT -- see [LICENSE](LICENSE). / MIT 许可证，见 [LICENSE](LICENSE)。