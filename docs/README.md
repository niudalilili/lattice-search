# Documentation / 文档索引

Everything in this folder and in `../notes/` is written in Chinese (lab notebook style);
the code and the top-level README are in English.

本目录与 `../notes/` 下的内容为中文原始记录；代码与顶层 README 为英文。

## Start here / 从这里开始

| 文件 | 内容 |
|---|---|
| [CLAIMS.md](CLAIMS.md) | **唯一当前结论台账**（L0–L4 证据等级） |
| [修复施工文档-v4.md](修复施工文档-v4.md) | 正确性整改施工单、阶段门与验收标准 |
| [整改完成报告-2026-12-11.md](整改完成报告-2026-12-11.md) | 本次执行结果、实测数据与剩余缺口 |
| [技术报告-2026-12-08.md](技术报告-2026-12-08.md) | 历史报告；结构性结论已撤回，仅作记录 |
| [施工文档.md](施工文档.md) | 历史工程规格书；当前施工以 v4 为准 |
| [环境部署.md](环境部署.md) | 环境搭建与依赖说明（无需 WSL） |
| [research-plan.md](research-plan.md) | 最初的研究计划（问题、路线、里程碑） |
| [literature-digest-2026.md](literature-digest-2026.md) | 文献速递与对 BD / HM 论文的摘录 |

## Key analyses / 关键分析（在 ../notes/）

| 文件 | 结论 |
|---|---|
| [why-not-0292.md](../notes/why-not-0292.md) | **历史文档，结构性结论已撤回** |
| [information-delta.md](../notes/information-delta.md) | 历史信息–delta 观察；25 bit 为解析估计 |
| [boundary-mt.md](../notes/boundary-mt.md) | 历史 delta_max(m,t) 表；范围有限 |
| [edge-softness.md](../notes/edge-softness.md) | 历史软边界记录；范围有限 |
| [linearization.md](../notes/linearization.md) | 线性化实验记录 |
| [hm-family.md](../notes/hm-family.md) | **历史文档，HM 实现不一致，结论已撤回** |
| [multivar-toy.md](../notes/multivar-toy.md) | 多变量最小实现的两个玩具 |
| [ilp.md](../notes/ilp.md) | **历史文档；旧方阵约束下的结果** |
| [audit-2026-12-08.md](../notes/audit-2026-12-08.md) | 静默失败审计（历史） |
| [frontier.md](../notes/frontier.md) | 历史 390 格前沿扫描 |

## Data / 数据

`../notes/release/v4/` 是当前发布数据；历史 `../notes/*.jsonl` 只读保留。
新版记录走 schema v2（`lattice_search/release_records.py`），校验命令：

```bash
python scripts/check_records.py notes/release/v4/experiments.jsonl --strict --unique --require-commit
```