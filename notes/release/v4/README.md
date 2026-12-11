# Release v4 data

Generated 2026-12-11 from code revision `8640dc2-dirty` (the repair changes were
not yet committed). Each `experiments.jsonl` / `info_delta.jsonl` row is schema
v2 and carries the instance seed, matrix rank/kind, determinant convention,
timing split and a `p*q == N` receipt when recovered.

| File | Contents |
|---|---|
| `experiments.jsonl` | 4 headline seeds + 5 timing repeats + 150-point 512-bit grid |
| `info_delta.jsonl` | 25 exact-point information→delta runs at `delta=0.2929` |
| `hm_geometry.jsonl` | HM expanded/formal row/column/rank census |
| `sublattice_search.jsonl` | fixed-target-rank subset search (small/incomplete) |
| `SUMMARY.md` | generated tables; do not hand-edit |

Validate:

```bash
python scripts/check_records.py notes/release/v4/experiments.jsonl --strict --unique --require-commit
python scripts/check_records.py notes/release/v4/info_delta.jsonl --strict --unique --require-commit
```

Regenerate:

```bash
python scripts/run_v4.py --suite headline
python scripts/run_v4.py --suite benchmark
python scripts/run_v4.py --suite boundary
python scripts/run_v4.py --suite hm_geometry
python scripts/run_v4.py --suite sublattice
python scripts/run_v4.py --suite info
python scripts/release_summary.py
```
