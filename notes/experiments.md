# 实验记录总表（自动生成）

> ## ⚠ 2026-12-08 族语义更正
>
> **2026-12-08 族语义更正：`bd_sublattice` 改为 y_e=True；此前的 no-e 数据仅作负对照。**
>
> 更正前 `bd_sublattice` 默认指向 `_build(x_e=True, y_e=False)`（y-shift 不带 e），那正好是「margin 可以很大但短向量在根处不消失」的族；`repro/e2_bd.py` 的 E2 sweep 行、`E2-bd-sublattice-m2-t1-*` 以及 `E2-diagnostic-…-noy-e` 都属于这一类，**只能当负对照读，不能当绑定结果引用**。更正后 `bd_sublattice` = y_e=True（真实 BD 族），no-e 版本改名为 `bd_published`；`G3-*` 行均为更正后的实测。

> 本文件由 `scripts/render_experiments.py` 从 `notes/experiments.jsonl` 渲染，**不要手改**。
> jsonl 是 append-only 的原始账本（历史留痕）；下面的表是 **dedupe 后**的分析视图：
> 同一实验重复跑过的行已按 (family, params, N_bits, delta) 归并，只保留 timestamp 最新的一条，被合并的 id 记在 `merged_from` 列。
> `margin` 单位 bits；`recovered` 为因子找回；`seconds` 为 LLL 约化耗时（null = 未记录）。

| id | family | dim | margin | recovered | seconds |
|---|---|---:|---:|:---:|---:|
| `E2-canonical-512-m6-t3` | canonical | 49 | -150.610 | no | — |
| `E2-diagnostic-512-m6-t3-noy-e` | bd_sublattice | 49 | +505.000 | no | — |
| `E2-bd-sublattice-m2-t1-256b-d0450` † | bd_sublattice | 9 | -6.126 | no | 0.0004 |
| `E2-rect-m1-t0-256b-d0250` † | rect | 3 | -2.136 | no | 0.0001 |
| `E2-bd-sublattice-m2-t1-256b-d0250` † | bd_sublattice | 9 | +55.455 | no | 0.0004 |
| `G3-256-d0140-m3-t0` † | bd_sublattice | 10 | +51.146 | yes | 0.0427 |
| `G3-1024-d0245-m3-t0` | bd_sublattice | 10 | +4.228 | yes | 0.0650 |
| `G3-512-d0245-m3-t0` | bd_sublattice | 10 | -0.836 | yes | 0.0620 |
| `G3-1024-d0260-m3-t0` | bd_sublattice | 10 | -26.636 | no | — |
| `E2-rect-m1-t0-256b-d0250` † | rect | 3 | -2.292 | no | 0.0001 |
| `E2-bd-sublattice-m2-t1-256b-d0450` † | bd_sublattice | 9 | -90.786 | no | 0.0005 |
| `E2-bd-sublattice-m2-t1-256b-d0250` † | bd_sublattice | 9 | -28.960 | no | 0.0004 |
| `G3-1024-d0265-m4-t1` | bd_sublattice | 20 | -48.400 | yes | — |
| `G3-1024-d0267-m4-t1-margin` † | bd_sublattice | 20 | -55.164 | yes | — |
| `G3-1024-d0268-m4-t1-margin` † | bd_sublattice | 20 | -56.230 | no | — |
| `G3-512-d0266-m4-t1-margin` † | bd_sublattice | 20 | -32.818 | yes | — |
| `G3-512-d0245-m3-t0-baseline` | bd_sublattice | 10 | -1.590 | yes | — |
| `E1-wiener-1024` | wiener | 1 | — | yes | — |

† 该行为重复实验合并后的代表行，被并入的行：
- `E2-bd-sublattice-m2-t1-256b-d0450` ← ['E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450']
- `E2-rect-m1-t0-256b-d0250` ← ['E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250']
- `E2-bd-sublattice-m2-t1-256b-d0250` ← ['E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250']
- `G3-256-d0140-m3-t0` ← ['E2-bd-sublattice-m3-t0-256b-d0140']
- `E2-rect-m1-t0-256b-d0250` ← ['E2-rect-m1-t0-256b-d0250', 'E2-rect-m1-t0-256b-d0250']
- `E2-bd-sublattice-m2-t1-256b-d0450` ← ['E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450', 'E2-bd-sublattice-m2-t1-256b-d0450']
- `E2-bd-sublattice-m2-t1-256b-d0250` ← ['E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250', 'E2-bd-sublattice-m2-t1-256b-d0250']
- `G3-1024-d0267-m4-t1-margin` ← ['G3-1024-d0267-m4-t1']
- `G3-1024-d0268-m4-t1-margin` ← ['G3-1024-d0268-m4-t1']
- `G3-512-d0266-m4-t1-margin` ← ['G3-512-d0266-m4-t1']
