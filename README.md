# lattice-search

RSA 小根攻击（Coppersmith / Boneh–Durfee 家族）的**可复现构造搜索框架**。

> 结论摘要：1024-bit RSA，`d ≤ N^0.267`，20 维格，约 50 ms 分解成功；
> 并证明该移位集是**极小的方基**，不存在合法子格——0.292 需要换族而非换参数。
> 详见 `docs/技术报告-2026-12-08.md`。

## 快速开始

```powershell
python scripts/check_env.py            # 环境自检，末行应为 READY
python -m unittest discover -s tests   # 390 项测试
python repro/wiener.py                 # 1024-bit 基线自检
python repro/e2_bd.py --family bd_sublattice --bits 1024 --delta 0.265 --m 4 --t 1
# → recovered=true, 512+512 bit, dim=20, ~50 ms
```

## 模块状态（22 个模块，全部有测试）

| 模块 | 状态 | 作用 |
|---|---|---|
| `poly.py` | ✅ | 稀疏二元多项式 |
| `lll.py` | ✅ | 精确 LLL 参照实现（dim ≲ 60） |
| `backends.py` | ✅ | FLINT 优先 / 纯 Python 兜底 |
| `lattice.py` | ✅ | 建格 + FLINT 精确行列式 + HH 判据 |
| `bound.py` | ✅ | 小私钥多项式与成功率判据 |
| `bd_det.py` | ✅ | BD 族解析行列式（与 FLINT 误差 < 1e-4） |
| `shift.py` | ✅ | 族注册表（`rect` / `bd_sublattice` / 4 个变体） |
| `family_rect.py` | ✅ | x-shift 基线族 |
| `family_bd.py` | ✅ | BD 族四变体 + 负对照 |
| `family_lin.py` | 🟡 | 线性化（负结果，δ→0.163） |
| `family_trim.py` | 🟡 | 子格裁剪（证明不可能） |
| `family_uvec*.py` | 🟡 | (u,x,y) 基探索（t≥1 非方阵） |
| `col_absorb.py` | ✅ | 列消元判定（无可消元列） |
| `det_analysis.py` | ✅ | G1 门：解析 vs 数值行列式 |
| `optimize.py` | ✅ | 网格 / 坐标下降 / δ 二分 / G2 |
| `verify.py` | ✅ | 验证层：短向量→多项式→resultant→因子 |
| `experiment.py` | ✅ | 记录器（§5 schema）+ 三道门 |
| `instance.py` | ✅ | RSA 实例生成（真根 `p+q`，`Y=4√N`） |
| `model.py` | ✅ | Shift/Instance/Score 契约 |
| **`family_hm.py`** | ❌ | **未实现**（Herrmann–May 线性化族，E4 缺口） |

## 实测定标（本机 Windows 11 / Ryzen 7 8845HS）

| 操作 | 规模 | 耗时 |
|---|---|---|
| LLL | dim 200 / 1000-bit | 2.11 s（python-flint） |
| resultant | deg 12 / 3000-bit | 0.015 s（FLINT） |
| 完整攻击 | 1024-bit / δ=0.265 | ~50 ms |

## 目录

```
docs/            施工文档、技术报告、环境部署
lattice_search/  框架本体（22 模块）
repro/           E1/E2/E3 运行器
scripts/         环境自检、探针、前沿扫描
tests/           390 项 unittest
notes/           实验记录（jsonl 为唯一事实源）+ 11 份分析
```