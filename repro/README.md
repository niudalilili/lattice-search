# repro/ —— 基线复现

| 文件 | 对应实验 | 状态 |
|---|---|---|
| `wiener.py` | E1 | ✅ 1024-bit 自检通过 |
| `bd.py`（待建） | E2 | Boneh–Durfee 双变量，dim 30–120 |
| `practical.py`（待建） | E3 | DCC 2023：d ≤ N^0.285 @ 1024-bit |
| `herrman_may.py`（待建） | E4 | unravelled linearization |
| `ryan2024.py`（待建） | E5 | 多变量已知模数框架 |

每个脚本必须能独立运行并打印一行结果（`instance, delta, dim, recovered`）。