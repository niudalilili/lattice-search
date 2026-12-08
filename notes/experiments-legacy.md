# 历史记录说明：experiments.jsonl 的一次性回填（2026-12-08）

> 本文件说明 **2026-12-08 对 `notes/experiments.jsonl` 做过的一次破坏性整理**，
> 以便任何人在 git 之外也能读懂当时的决定。回滚点：commit `3e273eb`（回填前的原样）。

## 1. 为什么需要回填

`bd_sublattice` 这个族名在 2026-12-08 前后**指向了两个不同的格**：

| 时期 | 实际构造 | 语义 |
|---|---|---|
| 2026-12-08 10:10 +08:00 之前 | `_build(x_e=True, y_e=False)` | y-shift 不带 e，HH 前提被破坏；margin 可以很大但短向量不在根处消失 |
| 之后（更正后） | `_build(x_e=True, y_e=True)` | 正确的 BD 族（现在是默认），no-e 版本改名 `bd_published` |

§5 契约原本没有记录「用的是哪个变体」的字段，所以更正之后，**历史行无法从记录本身区分**。
两个族的 margin 能差 85 bit（实测：同样 m=2 t=1 256-bit，更正前 +55.455，更正后 −28.960），
因此这不是格式问题，是**会把结论读反**的问题。

## 2. 新增字段与判定规则（不看语义猜测，只看时间戳）

`params.y_e` 是唯一区分两个族的字段：

```
family == "bd_sublattice" 且 t >= 1:
    timestamp <  2026-12-08T10:10+08:00  ->  y_e = false   (当时默认族是 no-e 版本)
    timestamp >= 2026-12-08T10:10+08:00  ->  y_e = true    (更正后的正确族)
t == 0                                   ->  y_e = null    (没有 y-shift 行，字段无意义)
family in {bd_published, bd_plain}       ->  y_e = false
family in {bd_briefed, bd_dual}          ->  y_e = true
rect / wiener / canonical / 其他无 y-shift 族 ->  y_e = null
```

**10:10 这个分界的依据**：lead 在 2026-12-08 10:13 发出族语义更正通知；
更正前最后一次写入是 09:48（A5 的 G3 记录），更正后最早的实测记录是 10:14:15（G3 边界组）。
10:10 落在两者之间，不会把两个族的行切到同一边。
用时间而不是「猜测作者意图」，是因为 49 行数据里意图无法复核，而时间戳是记录自身携带的事实。

## 3. 这次做过的破坏性操作（同一 commit，可从 git 还原）

1. 删除全部 `BK-` / `BK2-` / `BK3-` / `BK4-` 派生行（**70 行**，清单见 §5）。
   它们是之前试图「用新增行补字段」的产物，彼此语义矛盾（有的把 no-e 行标成 `y_e=true`），属于污染源。
2. 就地回填 `params.y_e`（按 §2 规则），并删除派生行遗留的 `superseded_record` / `superseded_params` 键。
3. `E2-canonical-512-m6-t3`：canonical 族**不产生 y-shift 行**，其 `t=3` 只是声明而非 y-shift 数量。
   按规则 `null` 只允许配 `t=0`，故把存储的 `t` 置 0，原值保留在 `params.t_declared_by_lead` 并写入 notes。
   **这是唯一一处改了非 y_e 字段的行。**
4. 给所有 `y_e = null` 的行在 notes 补一句「y_e irrelevant」说明（规则要求）。

## 4. 结果

| 项 | 值 |
|---|---|
| 回填前行数 | 119 |
| 删除 BK-* 行 | 70 |
| 回填后行数 | 49（写入时）；截至 2026-12-08 10:33 为 51，另 2 行是并行的 E2 sweep 追加 |
| 回填后 `validate() == []` 的行 | 全部通过（写入时 49/49；10:33 复查 51/51） |

## 5. 被删除的 BK-* id 清单（字母序，供事后检索）

```
BK-E1-wiener-1024
BK-E2-bd-sublattice-m2-t1-256b-d0250
BK-E2-bd-sublattice-m2-t1-256b-d0450
BK-E2-canonical-512-m6-t3
BK-E2-diagnostic-512-m6-t3-noy-e
BK-E2-rect-m1-t0-256b-d0250
BK2-E2-bd-sublattice-m2-t1-256b-d0250
BK2-E2-bd-sublattice-m2-t1-256b-d0450
BK2-E2-bd-sublattice-m3-t0-256b-d0140
BK2-E2-canonical-512-m6-t3
BK2-E2-diagnostic-512-m6-t3-noy-e
BK2-G3-1024-d0245-m3-t0
BK2-G3-1024-d0260-m3-t0
BK2-G3-1024-d0265-m4-t1
BK2-G3-1024-d0267-m4-t1
BK2-G3-1024-d0268-m4-t1
BK2-G3-256-d0140-m3-t0
BK2-G3-512-d0245-m3-t0
BK2-G3-512-d0245-m3-t0-baseline
BK2-G3-512-d0266-m4-t1
BK3-E1-wiener-1024
BK3-E2-bd-sublattice-m2-t1-256b-d0250
BK3-E2-bd-sublattice-m2-t1-256b-d0450
BK3-E2-bd-sublattice-m3-t0-256b-d0140
BK3-E2-canonical-512-m6-t3
BK3-E2-diagnostic-512-m6-t3-noy-e
BK3-E2-rect-m1-t0-256b-d0250
BK3-G3-1024-d0245-m3-t0
BK3-G3-1024-d0260-m3-t0
BK3-G3-1024-d0265-m4-t1
BK3-G3-1024-d0267-m4-t1
BK3-G3-1024-d0268-m4-t1
BK3-G3-256-d0140-m3-t0
BK3-G3-512-d0245-m3-t0
BK3-G3-512-d0245-m3-t0-baseline
BK3-G3-512-d0266-m4-t1
BK4-BK-E2-bd-sublattice-m2-t1-256b-d0250
BK4-BK-E2-bd-sublattice-m2-t1-256b-d0450
BK4-BK-E2-diagnostic-512-m6-t3-noy-e
BK4-BK2-E2-canonical-512-m6-t3
BK4-BK2-G3-1024-d0265-m4-t1
BK4-BK2-G3-1024-d0267-m4-t1
BK4-BK2-G3-1024-d0268-m4-t1
BK4-BK2-G3-512-d0266-m4-t1
BK4-BK3-E1-wiener-1024
BK4-BK3-E2-bd-sublattice-m2-t1-256b-d0250
BK4-BK3-E2-bd-sublattice-m2-t1-256b-d0450
BK4-BK3-E2-diagnostic-512-m6-t3-noy-e
BK4-BK3-E2-rect-m1-t0-256b-d0250
BK4-BK3-G3-1024-d0245-m3-t0
BK4-BK3-G3-1024-d0260-m3-t0
BK4-BK3-G3-256-d0140-m3-t0
BK4-BK3-G3-512-d0245-m3-t0
BK4-BK3-G3-512-d0245-m3-t0-baseline
BK4-E1-wiener-1024
BK4-E2-bd-sublattice-m2-t1-256b-d0250
BK4-E2-bd-sublattice-m2-t1-256b-d0450
BK4-E2-bd-sublattice-m3-t0-256b-d0140
BK4-E2-canonical-512-m6-t3
BK4-E2-diagnostic-512-m6-t3-noy-e
BK4-E2-rect-m1-t0-256b-d0250
BK4-G3-1024-d0245-m3-t0
BK4-G3-1024-d0260-m3-t0
BK4-G3-1024-d0265-m4-t1
BK4-G3-1024-d0267-m4-t1
BK4-G3-1024-d0268-m4-t1
BK4-G3-256-d0140-m3-t0
BK4-G3-512-d0245-m3-t0
BK4-G3-512-d0245-m3-t0-baseline
BK4-G3-512-d0266-m4-t1
```
