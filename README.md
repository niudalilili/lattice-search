# lattice-search

**A reproducible construction-search framework for RSA small-private-exponent attacks
(Coppersmith / Boneh–Durfee), with claim-graded experiments recorded at the scope they
actually support.**

**一个用于 RSA 小私钥攻击（Coppersmith / Boneh–Durfee）的可复现构造搜索框架，按证据等级记录实验结果，不把有限观察写成普遍结论。**

[![tests](https://github.com/niudalilili/lattice-search/actions/workflows/tests.yml/badge.svg)](https://github.com/niudalilili/lattice-search/actions/workflows/tests.yml)
![python](https://img.shields.io/badge/python-3.11%2B-blue)
![license](https://img.shields.io/badge/license-MIT-lightgrey)
![release](https://img.shields.io/github/v/release/niudalilili/lattice-search)

[English](#english) · [简体中文](#中文)

> **Status / 状态（2026-12-11, v0.2.0）**
> The correctness-repair pass is complete for the engineering scope. Unsupported
> structural claims were withdrawn, rectangular low-rank lattices are handled,
> and release experiments use schema v2. Research remains open where marked L0/L1.
> See [docs/CLAIMS.md](docs/CLAIMS.md) and
> [docs/整改完成报告-2026-12-11.md](docs/整改完成报告-2026-12-11.md).
>
> 工程范围内的正确性整改已完成：撤回无证据的结构性主张、统一矩形低秩格处理、
> 启用 schema-v2 发布记录。仍为 L0/L1 的研究问题保持开放。当前结论以
> [docs/CLAIMS.md](docs/CLAIMS.md) 为准。
>
> **v0.2.0 发布数据：** [SUMMARY.md](notes/release/v4/SUMMARY.md) ·
> [执行报告](docs/整改完成报告-2026-12-11.md) · [CHANGELOG](CHANGELOG.md)
> — 1024-bit 头部 4/4；端到端 wall 中位数 3.19 s；矩形格与 schema v2 已落地。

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

Quality gates: **G1** closed-form vs exact determinant, **G2** dimension trend,
**G3** an actual factorisation, **G4** public-claim traceability, **G5** public API smoke.
The number of tests is not itself evidence.

### Current evidence status

| Item | Status after the 2026-12-11 audit |
|---|---|
| End-to-end factorisation | **L2**: 1024-bit, `m=4,t=1,delta=0.265`, 4/4 seeds; every success requires `p*q == N` |
| Highest observed success point | **L2, bounded grid**: 512-bit `m=5,t=1` at 0.267 is 5/5; `m=4,t=1` is 2/5; **not a supremum** |
| End-to-end timing | **L2**: wall median 3.19 s over 5 repeats; LLL median 0.038 s |
| Sub-lattice reachability of 0.2929 | **Open**. Earlier “no legal sublattice” proof was withdrawn |
| Information needed for 0.2929 | **L2 exact-point test**: 24 known bits recovered 5/5 at 512-bit, `delta=0.2929` |

The reported soft boundary (`0.245-0.250`) applies to the measured `t=0`, 512-bit setting,
not to every family or parameter range. See [docs/CLAIMS.md](docs/CLAIMS.md).

### Quick start

```bash
git clone https://github.com/niudalilili/lattice-search.git
cd lattice-search
pip install --index-url https://pypi.org/simple -r env/requirements-lock.txt
python scripts/check_env.py            # environment probe (LLL + resultant micro-benchmarks)
python -m unittest discover -s tests   # full unittest suite
```

Reproduce the fixed headline cell with seed 5:

```bash
python repro/e2_bd.py --family custom_all_yshift_e --bits 1024 \
  --delta 0.265 --m 4 --t 1 --seed 5 --no-record
# margin -48.356; recovered true; p_bits/q_bits 512/512;
# reduce_seconds ~0.04; wall_seconds ~3; lll_calls 1
```

> Note the negative margin: the Howgrave-Graham condition is **sufficient, not necessary**.
> Attacks succeed well past it. This repo measures that gap instead of hiding it.

### Negative and open paths (revised)

| Path | Current status | Reason |
|---|---|---|
| More `y`-shifts (`t >= 2`) | observed saturation, limited grid | only tested on small `m`; not a theorem |
| Linearisation | worse in the tested implementation | higher `u` weight; construction-specific |
| Sub-lattice trimming | **reopened** | rectangular full-row-rank bases are valid low-rank lattices |
| `(u, x, y)` restricted basis | **reopened** | previous check conflated a fixed column choice with every possible basis |
| Column elimination / ILP | only tested under the old square-only constraint | does not rule out rectangular sub-lattices |

**Withdrawn statement:** the earlier claim that the shift set is a “minimal square basis” and
that no legal sublattice exists. A full-rank `r x k` row basis with `r < k` still defines a
rank-`r` lattice with Gram covolume. Rectangular bases and different column choices must be
searched before any structural conclusion is published.

### The other half: information buys delta (limited evidence)

Knowing the high bits of `y0 = p + q` shifts the root (`y0 = y_known + z`), leaving the
polynomial shape unchanged with a smaller bound `Z`:

| known bits | 0 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| observed `delta_max` (single seed) | 0.2695 | 0.3080 | 0.3466 | 0.3903 | 0.4350 |

The reverse table is historical/analytic. The rerun at the exact point `delta=0.2929`
(512-bit, `m=4,t=1`, five seeds) found that **20 known bits recovered 3/5, while 24, 25, 26
and 32 bits all recovered 5/5**. This supports “24 bits suffice in this tested setting”; it
does not establish 24 as a minimum.

### Layout

```
lattice_search/   families, lattice, determinants, verification, records
  family_bd.py    custom all-k y-shift families + restricted-k candidate
  family_rect.py  x-shift-only baseline
  family_hm.py    explicit hm_xy_expanded / hm_legacy_1plusy split
  hm_unravelled.py formal three-variable (u,x,y) candidate
  family_trim.py  lane trimming; rectangular trims are valid lattices
  partial.py      information -> delta (known high bits of p+q)
  multivar.py     minimal k-variable Coppersmith (k <= 3)
  verify.py       short vectors -> resultant -> factors (G3)
  release_records.py schema-v2 release records
  det_analysis.py G1: closed-form vs exact determinant
repro/            E1 Wiener, E2 end-to-end, E3 practical-bound runners
scripts/          env probe, frontier scan, v4 release suites
tests/            unittest suite; count is not an evidence level
notes/            historical lab data (read-only)
notes/release/v4/ release-grade data generated from fixed protocols
docs/             claims ledger, repair spec, historical reports
```

Every current README number points to `notes/release/v4/` or to a historical file
explicitly marked as such. Historical files are not silently rewritten.

Code, tests and README are in English; the analysis notes under `notes/` and `docs/` are kept
verbatim in Chinese (lab notebook entries).

Start with:

- [docs/](docs/README.md) -- documentation index / 文档索引
- [docs/CLAIMS.md](docs/CLAIMS.md) -- the only current claims ledger
- [docs/整改完成报告-2026-12-11.md](docs/整改完成报告-2026-12-11.md) -- execution report
- [notes/release/v4/SUMMARY.md](notes/release/v4/SUMMARY.md) -- generated release tables
- [docs/技术报告-2026-12-08.md](docs/技术报告-2026-12-08.md) -- historical report (marked)
- [CHANGELOG.md](CHANGELOG.md) -- release history
- [notes/information-delta.md](notes/information-delta.md) -- historical information–delta work
- [notes/audit-2026-12-08.md](notes/audit-2026-12-08.md) -- the silent-failure audit

### Reproducing the current release observations

```bash
python scripts/run_v4.py --suite headline
python scripts/run_v4.py --suite benchmark
python scripts/check_records.py notes/release/v4/experiments.jsonl --strict --unique --require-commit
```

### Honest scope

- **Not** a general-purpose crypto tool. It attacks *artificially small* private exponents;
  real keys use full-size `d` and are unaffected.
- The 0.2929 reproduction is **not** achieved. Earlier structural explanations have been
  withdrawn pending a new, rank-aware search.
- HH margins are a sufficient vanishing condition, not an attack-success law; G3 decides.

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

质量门：**G1** 闭式 vs 精确行列式；**G2** 维度趋势；**G3** 真分解；
**G4** 主张可追踪；**G5** 公开 API 可调用。测试数量本身不算证据。

### 当前证据状态

| 项目 | 整改后的状态 |
|---|---|
| 端到端分解 | **L2**：1024-bit，`m=4,t=1,delta=0.265`，4/4 seeds；成功以 `p*q == N` 为准 |
| 已测最高成功点 | **L2，有限网格**：512-bit `m=5,t=1` 在 0.267 为 5/5，`m=4,t=1` 为 2/5；**不是上确界** |
| 端到端耗时 | **L2**：5 次重复 wall 中位数 3.19 s；LLL 中位数 0.038 s |
| 子格能否达到 0.2929 | **重新开放**；旧“无合法子格”论证因矩形格处理错误已撤回 |
| 0.2929 的信息代价 | **L2 精确点**：512-bit、`delta=0.2929` 下，24 个已知高位比特 5/5 恢复 |

所谓软边界（`0.245–0.250`）目前对应 `t=0`、512-bit 的特定设置，不能外推到所有族或参数。
详见 [docs/CLAIMS.md](docs/CLAIMS.md)。

### 快速开始

```bash
git clone https://github.com/niudalilili/lattice-search.git
cd lattice-search
pip install --index-url https://pypi.org/simple -r env/requirements-lock.txt
python scripts/check_env.py            # 环境自检（LLL 与 resultant 的微小基准）
python -m unittest discover -s tests   # 完整 unittest 套件
```

固定 seed=5 复现头部单元：

```bash
python repro/e2_bd.py --family custom_all_yshift_e --bits 1024 \
  --delta 0.265 --m 4 --t 1 --seed 5 --no-record
# margin -48.356；recovered true；512+512 bit；
# reduce_seconds ~0.04；wall_seconds ~3；lll_calls 1
```

> 注意 margin 是**负**的：Howgrave-Graham 条件是**充分不必要**。攻击能在远低于门槛处成功。
> 本仓库测量这个差值，而不是把它藏起来。

### 负结果与开放路径（修订）

| 路径 | 当前状态 | 原因 |
|---|---|---|
| 增加 `y`-shift（`t >= 2`） | 小网格观察到饱和 | 只测了小 `m`，不是定理 |
| 线性化 | 当前实现更差 | 依赖具体列权重，不能外推 |
| 子格裁剪 | **重新开放** | 矩形满行秩基仍是合法的低维格 |
| `(u, x, y)` 限制基 | **重新开放** | 旧检查把固定列选择误当成所有可能基 |
| 列消元 / ILP | 只在旧方阵约束下测过 | 不能排除矩形子格 |

**已撤回**：旧版“移位集是极小方基、因此不存在合法子格”的结论。
`r x k` 且 `r < k` 的行满秩基仍定义秩为 `r` 的格，并使用 Gram covolume；
在搜索矩形基与不同列选择之前，不得发布结构性结论。

### 另一半：信息换 delta（有限证据）

知道 `y0 = p + q` 的高位等于把根平移（`y0 = y_known + z`），多项式形状不变，
只是界从 `Y` 变成 `Z`：

| 已知位数 | 0 | 32 | 64 | 96 | 128 |
|---|---|---|---|---|---|
| 单 seed 观察 `delta_max` | 0.2695 | 0.3080 | 0.3466 | 0.3903 | 0.4350 |

反查表是历史解析估计。精确点 `delta=0.2929`（512-bit、`m=4,t=1`、5 seeds）重跑结果：
**20 bit 为 3/5，24/25/26/32 bit 均为 5/5**。这只说明“本设置下 24 bit 足够”，
不能证明 24 是最小值。

### 目录结构

```
lattice_search/   族、格、行列式、验证、记录
  family_bd.py    自定义 all-k y-shift 族 + restricted-k 候选
  family_rect.py  仅 x-shift 的基线族
  family_hm.py    hm_xy_expanded / hm_legacy_1plusy 显式拆分
  hm_unravelled.py 三变量 (u,x,y) 形式候选
  family_trim.py  按 lane 裁剪；矩形裁剪仍是合法低秩格
  partial.py      信息 → delta（已知 p+q 高位）
  multivar.py     最小 k 变量 Coppersmith（k <= 3）
  verify.py       短向量 → 结果式 → 因子（G3）
  release_records.py schema-v2 发布记录
  det_analysis.py G1：闭式 vs 精确行列式
repro/            E1 Wiener、E2 端到端、E3 实用界运行器
scripts/          环境自检、前沿扫描、v4 发布实验
tests/            unittest 套件；测试数量不等于证据等级
notes/            历史实验数据（只读）
notes/release/v4/ 固定协议生成的发布级数据
docs/             结论台账、整改施工单、历史报告
```

当前 README 数字指向 `notes/release/v4/`，或明确标注为历史数据；历史文件不会被静默改写。

代码、测试与 README 用英文；`notes/` 与 `docs/` 下的分析笔记按实验室记录原样保留中文。

建议从这几份开始：

- [docs/CLAIMS.md](docs/CLAIMS.md) —— 唯一当前结论台账
- [docs/整改完成报告-2026-12-11.md](docs/整改完成报告-2026-12-11.md) —— 执行结果与剩余缺口
- [notes/release/v4/SUMMARY.md](notes/release/v4/SUMMARY.md) —— 自动生成的发布数据表
- [docs/技术报告-2026-12-08.md](docs/技术报告-2026-12-08.md) —— 历史报告（已标注）
- [notes/information-delta.md](notes/information-delta.md) —— 历史信息–delta 工作
- [notes/audit-2026-12-08.md](notes/audit-2026-12-08.md) —— 「静默失败」审计

### 复现当前发布观察

```bash
python scripts/run_v4.py --suite headline
python scripts/run_v4.py --suite benchmark
python scripts/check_records.py notes/release/v4/experiments.jsonl --strict --unique --require-commit
```

### 诚实的边界

- **不是**通用密码工具。它攻击的是**人为缩小**的私钥指数；真实密钥用满长度 `d`，不受影响。
- 0.2929 **没有**被复现；旧版五条结构性解释已撤回，新的秩感知子格搜索仍在进行。
- HH margin 是短向量在整数上消失的充分条件，不是攻击成功定律；实际成败由 G3 单独决定。

---

## License / 许可

MIT -- see [LICENSE](LICENSE). / MIT 许可证，见 [LICENSE](LICENSE)。