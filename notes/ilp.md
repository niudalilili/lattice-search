# ILP shift selection (施工文档 §4.7, last item)

Program: pick x_r in {0,1} per shift row, subject to sum(x_r) == #columns
(a square table) and every column covered at least once; maximise the
Howgrave-Graham margin computed from the SAME integer matrix the runner uses
(`lattice.log2_abs_det`, FLINT exact determinant). Solved by exhaustive search
with the sole-cover pruning test; rows <= 20. Implemented in
`lattice_search/ilp.py`, tested in `tests/test_ilp.py` (10 tests).

## Result: the full family is optimal in every case

| bits | m | t | dim | full margin | ILP best margin | full optimal | s |
|---|---|---|---|---|---|---|---|
| 64 | 1 | 0 | 3 | -2.287 | -2.287 | True | 0.05 |
| 64 | 1 | 1 | 5 | -13.462 | -13.462 | True | 0.00 |
| 64 | 2 | 0 | 6 | -4.532 | -4.532 | True | 0.00 |
| 64 | 2 | 1 | 9 | -11.662 | -11.662 | True | 0.00 |
| 64 | 2 | 2 | 12 | -23.981 | -23.981 | True | 0.01 |
| 64 | 3 | 0 | 10 | -6.895 | -6.895 | True | 0.00 |
| 64 | 3 | 1 | 14 | -11.212 | -11.212 | True | 0.01 |
| 64 | 3 | 2 | 18 | -21.495 | -21.495 | True | 0.16 |
| 64 | 4 | 0 | 15 | -9.432 | -9.432 | True | 0.02 |
| 64 | 4 | 1 | 20 | -11.704 | -11.704 | True | 0.76 |
| 512 | 1 | 0 | 3 | -2.397 | -2.397 | True | 0.00 |
| 512 | 1 | 1 | 5 | -80.867 | -80.867 | True | 0.00 |
| 512 | 2 | 0 | 6 | -4.752 | -4.752 | True | 0.00 |
| 512 | 2 | 1 | 9 | -49.313 | -49.313 | True | 0.00 |
| 512 | 2 | 2 | 12 | -136.392 | -136.392 | True | 0.00 |
| 512 | 3 | 0 | 10 | -7.226 | -7.226 | True | 0.00 |
| 512 | 3 | 1 | 14 | -27.642 | -27.642 | True | 0.01 |
| 512 | 3 | 2 | 18 | -96.686 | -96.686 | True | 0.17 |
| 512 | 4 | 0 | 15 | -9.873 | -9.873 | True | 0.02 |
| 512 | 4 | 1 | 20 | -12.246 | -12.246 | True | 0.76 |

**20 / 20 cases**: no legal sub-lattice beats taking every shift.

## Why it cannot be better (the argument the search confirms)

Counting, not intuition:

1. A square table must keep exactly `#columns` rows, so a sub-lattice must DROP
   exactly `rows - columns` rows; for the canonical BD family `rows == columns`
   already, so the count says: drop nothing.
2. Dropping a row is only legal if its columns stay covered. The pruning pass
   (`pruned_candidates`) iterates sole-cover propagation; on these sizes every
   candidate drop set fails `is_square`, so the feasible set is exactly one
   point: the full family.
3. Therefore the ILP optimum equals the full family by *feasibility*, not by
   search luck -- which is why the same answer holds at 64-bit and 512-bit, and
   for every (m, t) with <= 20 rows.

Caveat, stated plainly: rows > 20 are **not searched** (`max_rows`), so for
m >= 5 the statement rests on the structural argument plus the fact that the
same pattern holds for all 20 smaller instances, not on an exhaustive run.
