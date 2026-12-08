"""Render the append-only experiment store as a Markdown table (single process)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lattice_search import experiment as ex

PATH = os.path.join("notes", "experiments.jsonl")
OUT = os.path.join("notes", "experiments.md")

#: Written at the top of the rendered table, verbatim. §5 records carry no
#: field for "which variant of the family produced this row", so the one thing
#: that makes old rows misreadable has to be stated where the table is read.
BANNER = (
    "> ## ⚠ 2026-12-08 族语义更正\n"
    ">\n"
    "> **2026-12-08 族语义更正：`bd_sublattice` 改为 y_e=True；此前的 no-e 数据仅作负对照。**\n"
    ">\n"
    "> 更正前 `bd_sublattice` 默认指向 `_build(x_e=True, y_e=False)`（y-shift 不带 e），"
    "那正好是「margin 可以很大但短向量在根处不消失」的族；`repro/e2_bd.py` 的 E2 sweep 行、"
    "`E2-bd-sublattice-m2-t1-*` 以及 `E2-diagnostic-…-noy-e` 都属于这一类，"
    "**只能当负对照读，不能当绑定结果引用**。更正后 `bd_sublattice` = y_e=True（真实 BD 族），"
    "no-e 版本改名为 `bd_published`；`G3-*` 行均为更正后的实测。\n"
)

HEADER = (
    "# 实验记录总表（自动生成）\n\n"
    + BANNER +
    "\n> 本文件由 `scripts/render_experiments.py` 从 `notes/experiments.jsonl` 渲染，"
    "**不要手改**。\n"
    "> jsonl 是 append-only 的原始账本（历史留痕）；下面的表是 **dedupe 后**的分析视图：\n"
    "> 同一实验重复跑过的行已按 (family, params, N_bits, delta) 归并，只保留 timestamp 最新的一条，"
    "被合并的 id 记在 `merged_from` 列。\n"
    "> `margin` 单位 bits；`recovered` 为因子找回；`seconds` 为 LLL 约化耗时（null = 未记录）。\n"
)


def fmt(x, spec="%.3f"):
    return "—" if x is None else (spec % x)


def render(rows):
    out = [HEADER, "| id | family | dim | margin | recovered | seconds |",
           "|---|---|---:|---:|:---:|---:|"]
    for r in rows:
        lat = r.get("lattice") or {}
        cond = r.get("condition") or {}
        run = r.get("run") or {}
        note = r.get("notes") or ""
        merged = ""
        if "merged_from=" in note:
            merged = note.split("merged_from=")[-1].strip()
        ident = "`{}`".format(r.get("id"))
        if merged:
            ident += " †"
        out.append("| {} | {} | {} | {} | {} | {} |".format(
            ident, r.get("family"), fmt(lat.get("dim"), "%d"),
            fmt(cond.get("margin_bits"), "%+.3f"),
            "yes" if run.get("factor_recovered") else "no",
            fmt(run.get("reduce_seconds"), "%.4f")))
    out.append("")
    out.append("† 该行为重复实验合并后的代表行，被并入的行：")
    for r in rows:
        note = r.get("notes") or ""
        if "merged_from=" in note:
            out.append("- `{}` ← {}".format(r.get("id"), note.split("merged_from=")[-1].strip()))
    return "\n".join(out) + "\n"


def main():
    raw = ex.load(PATH)
    rows = ex.dedupe(raw)
    text = render(rows)
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    print("raw rows: %d -> deduped: %d -> %s (%d bytes)"
          % (len(raw), len(rows), OUT, len(text.encode("utf-8"))))


if __name__ == "__main__":
    main()
