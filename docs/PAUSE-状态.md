# 暂停状态（2026-12-07 19:45）

> **历史文档（2026-12-11 标注）**：本文描述的是当时的暂停快照，不是当前状态。
> 当前结论以 [`CLAIMS.md`](CLAIMS.md) 为准，整改施工见 [`修复施工文档-v4.md`](修复施工文档-v4.md)。

> 用户主动暂停。所有子代理已停止，工作区已提交（git 4c74e15）。

## 1. 已完成且可用

| 模块 | 状态 |
|---|---|
| `lattice_search/model.py` | ✅ Shift/Instance/Score 契约 |
| `lattice_search/instance.py` | ✅ RSA 实例生成，真根 (k, p+q)，Y=4√N |
| `lattice_search/lattice.py` | ✅ 建格 + FLINT 精确行列式 + HH 判据 + 非方阵拒绝 |
| `lattice_search/bd_det.py` | ✅ BD 族解析行列式（与 FLINT 误差 <1e-4） |
| `lattice_search/family_rect.py` | ✅ 基线族（x-shift-only），21/21 测试绿 |
| `lattice_search/family_bd.py` | ✅ 四变体生成器，27/27 测试绿 |
| `lattice_search/verify.py` | ✅ 验证层（子集公因子 + c·L^p 检测），实测 m=3..8 可恢复 |
| `lattice_search/experiment.py` | ✅ 记录器 + G1/G2/G3 门 |
| `lattice_search/optimize.py` | ✅ 67 项测试（66 通过 + 1 expectedFailure） |
| `repro/e2_bd.py` | ✅ E2 运行器 |
| `repro/e3_practical.py` | ✅ E3 运行器 |

## 2. 已达成的研究结论

**G3（真分解）已达成**：1024-bit、δ=0.245、dim=10、65 ms 出因子。

| 修正 | 内容 |
|---|---|
| 根坐标 | `y0 = p+q`（不是 p+q−1，差 1 会让 f ≡ k mod e） |
| 根界 | `Y = 4·isqrt(N)+1`（AM-GM：p+q ≥ 2√N，故 2√N 是下界） |
| 行列式 | FLINT 精确 det + 位长取对数（浮点连乘在 dim≥25 下溢） |
| 非格检测 | 矩形移位集 rows>cols，`score()` 直接 raise（曾产生 +inf 假 margin） |

**实测边界**：m=3..6 的最大可恢复 δ ≈ **0.248**（1024-bit）。
**公因子规律**：短向量恒为同一线性因子 L=αxy−βx−α 的幂，`y0=(β+1)/α`，p=max(1,m−4)。
**2-adic 假设已否证**：换 X/Y 不影响 gcd 结构。

## 3. 未完成

| 项 | 状态 |
|---|---|
| `tests/test_det_analysis.py` | ❌ 7 failures / 1 error（G1 门未收敛） |
| `tests/test_verify.py::test_iroot_exact` | ❌ 1 个失败（二分差一，修复方案已定未落盘） |
| `notes/frontier.md` | ❌ RQ3 相图未生成（扫描被超时打断） |
| BD 0.2929 复现 | ❌ 未复现；朴素族渐近 0.2848，文献值需子格裁剪 |

## 4. 恢复工作的第一步

```
cd D:\Objet\2026\ai\rsa
python repro/e2_bd.py --family bd_sublattice --bits 1024 --delta 0.245 --m 3 --t 0 --seed 5
python -m unittest discover -s tests
```

优先级：①修 `iroot_exact`（一行）→ ②修 test_det_analysis（G1 门）→ ③跑 frontier（分批 + 增量落盘）。