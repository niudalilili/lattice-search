# Documentation / 文档索引

Everything in this folder and in `../notes/` is written in Chinese (lab notebook style);
the code and the top-level README are in English.

本目录与 `../notes/` 下的内容为中文原始记录；代码与顶层 README 为英文。

## Start here / 从这里开始

| 文件 | 内容 |
|---|---|
| [技术报告-2026-12-08.md](技术报告-2026-12-08.md) | 完整技术报告：方法、结果、五条负结果、可复现指令 |
| [施工文档.md](施工文档.md) | 工程规格书（模块、实验矩阵、质量门、完成度） |
| [环境部署.md](环境部署.md) | 环境搭建与依赖说明（无需 WSL） |
| [research-plan.md](research-plan.md) | 最初的研究计划（问题、路线、里程碑） |
| [literature-digest-2026.md](literature-digest-2026.md) | 文献速递与对 BD / HM 论文的摘录 |

## Key analyses / 关键分析（在 ../notes/）

| 文件 | 结论 |
|---|---|
| [why-not-0292.md](../notes/why-not-0292.md) | 为什么停在上限 0.267：五条独立证据 |
| [information-delta.md](../notes/information-delta.md) | 信息 → delta：25 个比特就能摸到 0.2929 |
| [boundary-mt.md](../notes/boundary-mt.md) | delta_max(m, t) 表，t 在 1 处饱和 |
| [edge-softness.md](../notes/edge-softness.md) | 边界是软的（seed 相关） |
| [linearization.md](../notes/linearization.md) | 线性化负结果与代数更正（u = xy − 1） |
| [hm-family.md](../notes/hm-family.md) | Herrmann–May 族非格基 |
| [multivar-toy.md](../notes/multivar-toy.md) | 多变量最小实现的两个玩具 |
| [ilp.md](../notes/ilp.md) | ILP 选移位：全选恒最优 |
| [audit-2026-12-08.md](../notes/audit-2026-12-08.md) | 静默失败审计（改变了结论的那一份） |
| [frontier.md](../notes/frontier.md) | 390 格前沿扫描 + margin 混淆矩阵 |

## Data / 数据

`../notes/*.jsonl` 是唯一事实源：每条结论都能追到某一行。
`../notes/experiments.jsonl` 走 schema 校验（`lattice_search/experiment.py`）。