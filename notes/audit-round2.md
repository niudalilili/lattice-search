# 审计 round 2 · 2026-12-08（只读，未改动任何代码）

> 对象：day-2 之后落地的 5 个新族模块 + `bd_det` + 全部新测试。
> 方法：全仓 grep + 逐处读上下文 + 单进程只读探针（脚本已删除，结论可复现见 §5）。
> **本轮不包含** lead 点名的 `family_hm` / `multivar` / `ilp` / E4 / E5 / E8 —— 探针确认这些文件**尚未落地**（§6）。

## 0. 一句话结论

- 🔴 **高危 2 条**：`family_lin` 的矩阵**精确行列式为 0（奇异）**，却通过了 `gen_lin` 的尺寸自检；`family_uvec.build` 默认 `strict=True` 会 **raise**，
  因此任何「try/except 后改用别的构造」的调用方都会把它 **静默降级**（这正是「族语义指错」的复发形态）。
- 🟡 **G1 覆盖缺口**：5 个新族的测试里**没有一条** `gate_g1` / `compare_det` / FLINT 精确 det 断言（只有 `test_family_lin.py:85` 和 `test_uvec_b.py:150` 直接调了 `fmpz_mat`，但都不是 det 对照）。
- 🟢 静默 `except: pass/continue`：新模块 **0 处**（只有 `family_uvec.py:177` 一个**有返回值**的 `except NonTriangularError`，且用于生成描述串，安全）。
- 🟢 无名阈值常量：新模块 **0 处**裸 `[:8]` 式的魔法数，阈值都有名字（`s`、`k_lin`、`t`）。
- 🟢 `unittest.main()`：5 个新测试文件全部有 `if __name__` 守卫。
- 🟢 「补零求 det / 非方阵当方阵」：**未发现**。`family_trim.gen_square_only` 与 `family_uvec.build` 都显式拒绝非方阵。

---

## 1. 🔴 高危 A：`family_lin` 是奇异方阵（行列式 = 0）

**证据**（512-bit，δ=0.25，单进程）：

| m,t | 矩阵 | FLINT 精确 log2|det| | 解析 det | 三角? |
|---|---|---|---|---|
| 1,1 | 5×5 方阵 | **-inf** | nan | False |
| 2,1 | 9×9 方阵 | **-inf** | nan | False |
| 3,1 | 14×14 方阵 | **-inf** | nan | False |

`log2_abs_det` 返回 `-inf` 意味着 **FLINT 精确整数 det == 0**。维度与 BD 完全一致（5/9/14），说明行数对上了，
但**秩不足**：`gen_lin` 生成的行之间存在整数线性相关。

**风险**：任何用 `family_lin` 跑出来的 margin 都是把「奇异格」当「合法格」算的 —— margin 可以很大，但 LLL 拿到的短向量来自
一个退化格，`Howgrave–Graham` 前提不成立。这类结论会**看起来像成功**。

**建议**：`family_lin.gen_lin` 增加与 `family_uvec.build` 同款守卫：构造后算 `rank`（`fmpz_mat(...).rank()`），
`rank < rows` 直接 raise `NonTriangularError`；并在测试里固定 `assertRaises`。

对应位置：[family_lin.py](D:\Objet\2026\ai\rsa\lattice_search\family_lin.py) 的 `gen_lin`（:104）与 `lin_dim`（:100）—— 尺寸自检只比了 **行数 vs 公式**，没比秩。

---

## 2. 🔴 高危 B：`family_uvec.build(strict=True)` 抛异常 → 调用方可能静默降级

**证据**：

| m,t | 结果 |
|---|---|
| 1,1 | `NonTriangularError: row 3 (y k=1 i=0 j=1): 1 support(s) outside the column set` |
| 2,1 | `NonTriangularError: row 6 (y k=2 i=0 j=1): 2 support(s) outside the column set` |
| 2,2 | `NonTriangularError: ...`（同一类问题，行数更多） |

**注意**：这个 `raise` **本身是好的设计**（它明说「不补零」），问题在于同一仓库里 `family_bd` / `family_trim` / `family_lin` 都是**返回列表**、
而 `family_uvec.build` 是**抛异常**。同一个 `shift.generate()` 门面下，三种失败语义并存：

| 族 | 非方阵时的行为 |
|---|---|
| `family_bd` | 正常返回（构造保证方阵） |
| `family_trim.gen_square_only` | 返回 **None** |
| `family_uvec.build` | **raise** `NonTriangularError` |
| `family_lin` | **静默返回奇异方阵**（见 §1） |

**风险**：`optimize` 的格点扫描里若写成 `try: gen(...) except: continue`，uvec 会被整体跳过而**不计数**，
最终报表呈现「该族不能达到 δ」而不是「该族全部构造失败」—— 与 round-1 §2 的 `shift.py` 问题同型。

**建议**：把三种语义收敛为一种：所有族统一 `-> list[Shift] | None`，且 `None` 必须带原因（例如返回 `(shifts, reason)`），
并在 `shift.generate()` 里统一转成「失败 + 原因」条目。

---

## 3. 🟡 G1 覆盖缺口（逐族）

| 族 / 模块 | 方阵? | 三角? | 精确 log2det | 解析 log2det | 相对误差 | G1 |
|---|---|---|---|---|---|---|
| `family_bd` m=2,t=1 | 9×9 ✔ | ✔ | 9603.694803540326 | 9603.694803540326 | **0.0** | 🟢 PASS |
| `family_bd` m=3,t=1 | 14×14 ✔ | ✔ | 21761.88087180538 | 21761.88087180538 | **0.0** | 🟢 PASS |
| `family_bd` m=4,t=1 | 20×20 ✔ | ✔ | 40957.09419847473 | 40957.09419847473 | **0.0** | 🟢 PASS |
| `family_trim` m=2,t=1 | 9×9 ✔ | ✔ | 9603.694803540326 | 9603.694803540326 | **0.0** | 🟢 PASS |
| `family_trim` m=3,t=1 | 14×14 ✔ | ✔ | 21761.88087180538 | 21761.88087180538 | **0.0** | 🟢 PASS |
| `family_lin` m=1..3 | 方阵但**奇异** | ✘ | **-inf** | nan | — | 🔴 **不可测** |
| `family_uvec` | build 抛异常 | — | — | — | — | 🔴 **不可测** |
| `family_uvec_b` | 解析式 only（7/11/16 维） | `is_triangular=True` | **未测**（无矩阵构造） | 7938.0 / 18434.0 / 35586.0 | — | 🟡 **只有解析式，无可对照矩阵** |
| `bd_det` | 解析式 | — | **未测** | m=3,t=1 → 21800.0 | — | 🟡 见下 |
| `col_absorb` | BD 9×9 / 14×14 | — | rank=9 / 14（满秩），det≠0 | — | — | 🟢 无异常 |

**关于 `bd_det` 与 `family_uvec_b` 的解析值**：两者都是闭式，**没有任何一条测试把它们与 FLINT 精确 det 对照**。
`bd_det.log2_det(512,512,0.25,3,1)=21800.0` 而 `family_bd m=3,t=1` 实测 **21761.88**，差 **38.1 bit**（相对 1.7e-3）。
这不是舍入误差，是**口径差异**（`bd_det` 用 `log2Y = log2N/2 + 2` 且 `log2e=512`，实测实例的 `e` 与 `Y` 由 `gen_rsa` 决定）。
**必须**给 `bd_det` 补一条「用真实 Instance 的 log2X/log2Y 代入后与 FLINT 精确 det 对齐」的 G1 断言，否则 E8 相图的每个点都不能追溯。

---

## 4. 🟡 其它发现

| 位置 | 问题 | 建议 |
|---|---|---|
| `family_uvec.py:177` | `except NonTriangularError as exc` 后调用 `column_census` 重新算一遍（产生描述串） | 安全，但会吞掉**非三角之外**的异常吗？不会（只捕 `NonTriangularError`）。**无需改** |
| `family_trim.gen_square_only` | 返回 `None` 时**不告诉调用方为什么**（行/列各多少） | 已有 `is_square` 可用，建议 `None` 改为 `(None, reason)` |
| `family_uvec_b.log2det` | 只依赖 `bd_det` 的 x/y pivot 约定，**没有自校验** | 建议内部断言 `dim_uvec == len(x_pivots)+len(y_pivots)`（当前 7/11/16 与 `dim` 一致，未触发） |
| 新测试 `test_family_lin/trim/uvec/uvec_b/col_absorb` | 全部**无 G1 断言** | 每族至少 1 条：`rel_err(log2_det_analytic, flint_exact_log2_det) < 1e-6` |

---

## 5. 可复现方式（本轮探针，跑完已删除脚本）

单进程、单线程、总耗时 **0.15 s + 0.02 s**，均在 60 s 预算内。等价代码：

```python
from lattice_search import family_bd as FB, family_trim as FT, family_lin as FL
from lattice_search import det_analysis as DA
from lattice_search.model import build_matrix
from lattice_search.instance import gen_rsa
inst, _ = gen_rsa(bits=512, delta=0.25, seed=5)
for m, t in ((2,1),(3,1),(4,1)):
    sh = FB.gen_bd(inst.N, inst.e, m, t)
    rows, _ = build_matrix(inst, sh)
    print(m, t, DA.flint_exact_log2_det(rows), DA.log2_det_analytic(inst, sh))
```

---

## 6. 🔴 未覆盖：lead 点名的对象尚未落地

探针结果（`Get-ChildItem -Recurse -Include *.py | Where-Object Name -match ...`）：

| 对象 | 状态 |
|---|---|
| `family_hm` | **(none)** —— 文件不存在 |
| `multivar` | **(none)** |
| `ilp` | **(none)** |
| `ryan` / `e5` | **(none)** |
| `e4` / `e8` / `phase_diagram` | **(none)** |

因此「对每个新族要求至少一条 G1 断言」中的 `family_hm` / `multivar` / `ilp` **无法执行**：它们既没有代码，也就没有可审计的实现。
E4/E5/E8 的结论同样**无法追溯**（`notes/*.jsonl` 里目前没有对应条目 —— 未测，不编）。

**等这些模块落地后，round 3 只需复核三件事**：
1. 新族是否也把「非方阵/奇异」的失败语义统一成 `None + 原因`；
2. 每族是否带了 `rel_err(analytic, flint_exact) < 1e-6` 的断言；
3. `notes/*.jsonl` 的每一行是否能反查到具体族 + (m,t,δ) + 维度 + 行列式两端。