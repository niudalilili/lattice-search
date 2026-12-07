# lattice-search

RSA 小根攻击（Coppersmith / Boneh–Durfee 家族）的**可复现构造搜索框架**。

目标见 `docs/施工文档.md`（v2）：把「选哪些移位多项式、构造哪个子格」从手艺变成可搜索、可复现、可判定的算法。

## 快速开始

```powershell
python scripts/check_env.py            # 环境自检（末行应 READY）
python -m unittest discover -s tests   # 10 项测试
python repro/wiener.py                 # 1024-bit 自检
```

## 模块状态

| 模块 | 状态 | 依赖 |
|---|---|---|
| `lattice_search/lll.py` | ✅ 精确 LLL（参照实现，dim ≲ 60） | 无 |
| `lattice_search/backends.py` | ✅ 后端调度（FLINT 优先，纯 Python 兜底） | python-flint（可选） |
| `lattice_search/poly.py` | ✅ 稀疏二元多项式 | 无 |
| `lattice_search/lattice.py` | ✅ 移位族 → 整数格 + log2 det | 无 |
| `lattice_search/bound.py` | ✅ Howgrave-Graham 成功率判据 | 无 |
| `lattice_search/optimize.py` | 🟡 网格搜索已通，ILP 未做 | 无 |
| `lattice_search/verify.py` | 🟡 骨架（结果式 / 出根校验） | python-flint / sympy |
| `repro/wiener.py` | ✅ 1024-bit 实测通过 | 无 |

## 实测定标（本机，Windows 11 / Ryzen 7 8845HS）

| 操作 | 规模 | 耗时 | 实现 |
|---|---|---|---|
| LLL | dim 200，1000-bit 条目 | 2.11 s | python-flint |
| LLL | dim 120，600-bit 条目 | 0.35 s | python-flint |
| resultant | deg 12，3000-bit 系数 | 0.015 s | FLINT |
| resultant | deg 5，2000-bit 系数 | 1.08 s | sympy |

**不需要 WSL**：`python-flint` 有原生 Windows wheel，自带 FLINT 的 LLL 与 resultant。
详见 `docs/环境部署.md` §4。

## 目录

```
docs/            施工文档、环境部署
lattice_search/  框架本体
repro/           基线复现（Wiener / Boneh-Durfee / ...）
scripts/         探针与基准（wheels / resultant / LLL）
tests/           单元测试（unittest，无依赖）
notes/           实验记录、边界判定、负结果
```