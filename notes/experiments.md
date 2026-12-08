# 实验记录总表（自动生成）

> 本文件由 `scripts/render_experiments.py` 从 `notes/experiments.jsonl` 渲染，**不要手改**。
> jsonl 是 append-only 的原始账本（历史留痕）；下面的表是 **dedupe 后**的分析视图：
> 同一实验重复跑过的行已按 (family, params, N_bits, delta) 归并，只保留 timestamp 最新的一条，被合并的 id 记在 `merged_from` 列。
> `margin` 单位 bits；`recovered` 为因子找回；`seconds` 为 LLL 约化耗时（null = 未记录）。

| id | family | dim | margin | recovered | seconds |
|---|---|---:|---:|:---:|---:|
| `E2-canonical-512-m6-t3` | canonical | 49 | -150.610 | no | — |
| `E2-diagnostic-512-m6-t3-noy-e` | bd_sublattice | 49 | +505.000 | no | — |
| `E2-bd-sublattice-m2-t1-256b-d0450` † | bd_sublattice | 9 | -6.126 | no | 0.0005 |
| `E2-rect-m1-t0-256b-d0250` † | rect | 3 | -2.263 | no | 0.0001 |
| `E2-bd-sublattice-m2-t1-256b-d0250` † | bd_sublattice | 9 | +55.455 | no | 0.0004 |
| `G3-256-d0140-m3-t0` † | bd_sublattice | 10 | +51.146 | yes | 0.0427 |
| `G3-1024-d0245-m3-t0` | bd_sublattice | 10 | +4.228 | yes | 0.0650 |
| `G3-512-d0245-m3-t0` | bd_sublattice | 10 | -0.836 | yes | 0.0620 |
| `G3-1024-d0260-m3-t0` | bd_sublattice | 10 | -26.636 | no | — |
| `E1-wiener-1024` | wiener | 1 | — | yes | — |

† 该行为重复实验合并后的代表行，被并入的行：
- `E2-bd-sublattice-m2-t1-256b-d0450` ← ['E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450']
- `E2-rect-m1-t0-256b-d0250` ← ['E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250']
- `E2-bd-sublattice-m2-t1-256b-d0250` ← ['E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250']
- `G3-256-d0140-m3-t0` ← ['E2-bd-sublattice-m3-t0-256b-d0140']
