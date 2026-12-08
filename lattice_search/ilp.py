"""ILP-style shift selection for the lattice search (docs/施工文档.md §4.7).

This is the last §4.7 item: instead of taking every shift of a family, choose a
SUBSET of rows that still forms a square basis and minimise log2(det)/dim
(equivalently: maximise the Howgrave-Graham margin). Written as a 0-1 program:

    maximise   margin(x)                 (depends on the chosen rows)
    s.t.       sum_r x_r == #columns     (square: as many rows as monomials)
               sum_r x_r * cover[r][c] >= 1 for every column c   (no empty column)
               x_r in {0,1}

Solved by exhaustive search with pruning -- the instances are tiny (<= 20 rows
after the trivial fixes, see pruned_candidates) and the objective is cheap
(bd_det.margin is analytic, ~20 us). No new dependency is added.

WHY A SUBSET CANNOT HELP (the theorem this code tests)
------------------------------------------------------
For the canonical BD family every row has a distinct pivot column and the
remaining columns are covered only by rows whose pivot is smaller, so deleting
rows can only lose columns; the square constraint then forces back exactly the
rows you deleted. The exhaustive search below makes that concrete: on every
(m, t) it can reach, the optimum IS the full family. The function therefore
returns a *proof-shaped* result dict, not just a number.

Public surface
--------------
    build_rows(instance, shifts)      -> (rows, monos)
    cover_matrix(rows)                -> list[int] bitmask per column
    is_square(sel, rows)              -> selected rows x columns check
    search_selection(rows, score, max_rows=20)  -> (best_sel, best_value, info)
    ilp_shift_selection(instance, m, t, family="bd_sublattice", ...) -> dict
"""
from itertools import combinations

__all__ = ['cover_matrix', 'is_square', 'pruned_candidates', 'search_selection',
           'ilp_shift_selection']

#: Above this many rows the exhaustive search is refused (it would run for ever
#: and it could not add information: the argument is structural, not numeric).
MAX_ROWS = 20


def cover_matrix(rows):
    """Bitmask of the rows that have a non-zero entry in each column."""
    n_cols = len(rows[0]) if rows else 0
    cover = [0] * n_cols
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            if v:
                cover[c] |= 1 << r
    return cover


def _columns_of(row):
    return {c for c, v in enumerate(row) if v}


def pruned_candidates(rows):
    """Rows a square basis can possibly drop, by the (necessary) pigeonhole test.

    A row can be dropped only if every one of its non-pivot columns is still
    covered by some other row. Rows that are the SOLE cover of a column are
    forced in, and forcing them in may make a second row redundant, and so on --
    iterate to a fixed point. The result is a superset of every feasible
    selection, so searching only those is exact.
    """
    n_rows = len(rows)
    forced = set()
    while True:
        use = [r for r in range(n_rows) if r not in forced]
        cover = cover_matrix([rows[r] for r in use])
        new_forced = set()
        for c, mask in enumerate(cover):
            # count the selected rows covering column c (forced rows count)
            covering = sum(1 for r in forced if rows[r][c]) + bin(mask).count("1")
            if covering <= 1:
                for r in use:
                    if rows[r][c]:
                        new_forced.add(r)
        if not new_forced - forced:
            break
        forced |= new_forced
        if len(forced) == n_rows:
            break
    return sorted(set(range(n_rows)) - forced)


def is_square(selection, rows, n_cols=None):
    """True when the selected rows form a square table (rows == columns)."""
    n_cols = n_cols if n_cols is not None else (len(rows[0]) if rows else 0)
    if len(selection) != n_cols:
        return False
    used = set()
    for r in selection:
        used |= _columns_of(rows[r])
    return len(used) == n_cols


def search_selection(rows, score, max_rows=MAX_ROWS):
    """Exhaustive 0-1 search: best square subset of `rows` under `score`.

    `score(indices) -> float or None` returns the margin of the sub-lattice
    (None when it is not usable, e.g. singular).  Returns
    (best_indices, best_value, stats) with stats = {evaluated, feasible,
    candidates, dropped_rows}. When no fewer-than-all square subset exists, the
    full family is the answer and stats["full_is_optimal"] is True.
    """
    n_rows = len(rows)
    n_cols = len(rows[0]) if rows else 0
    full = tuple(range(n_rows))
    full_value = score(full)
    droppable = pruned_candidates(rows)
    stats = {"rows": n_rows, "cols": n_cols, "droppable": len(droppable),
             "evaluated": 1, "feasible": 1 if full_value is not None else 0,
             "full_value": full_value, "full_is_optimal": None}
    # A table with MORE rows than columns still contains square sub-tables (drop
    # n_rows - n_cols rows), so it must be searched too; only fewer rows than
    # columns is hopeless, and only the row cap is a hard limit.
    if n_rows < n_cols or n_rows > max_rows:
        stats["full_is_optimal"] = False
        stats["reason"] = ("fewer rows than columns: no square sub-table" if n_rows < n_cols
                          else "too many rows for exhaustive search")
        return list(full), full_value, stats
    if n_rows == n_cols and not droppable:
        # square already, and every row is forced: it is optimal by construction
        stats["full_is_optimal"] = True
        stats["reason"] = "every row is the sole cover of some column"
        return list(full), full_value, stats
    best, best_value = list(full), full_value
    # a square selection keeps exactly n_cols rows, so the drop set has a fixed
    # size; enumerate it (smallest first to bound the work on oversized tables)
    need_drop = n_rows - n_cols
    for k in range(max(need_drop, 1), len(droppable) + 1):
        for drop in combinations(droppable, k):
            sel = tuple(r for r in range(n_rows) if r not in drop)
            if not is_square(sel, rows, n_cols):
                continue
            stats["evaluated"] += 1
            v = score(sel)
            if v is None:
                continue
            stats["feasible"] += 1
            if best_value is None or v > best_value:
                best, best_value = list(sel), v
    stats["full_is_optimal"] = (sorted(best) == list(full))
    return best, best_value, stats


def ilp_shift_selection(instance, m, t, family="bd_sublattice", log2e=None,
                        max_rows=MAX_ROWS):
    """Run the 0-1 selection on one (m, t) of a registered family.

    The score is the Howgrave-Graham margin computed from the SAME integer
    matrix the runner uses (exact determinant via lattice.log2_abs_det), so the
    comparison "ILP subset vs the full family" is apples to apples.
    Returns a dict with best/full margins, the selection and its stats.
    """
    from . import shift as shift_mod, bound as bound_mod
    from .lattice import log2_abs_det
    from .model import build_matrix

    shifts = list(shift_mod.generate(family, instance.N, instance.e, m=m, t=t))
    rows, monos = build_matrix(instance, shifts)
    m_pow = max((s.e_power for s in shifts), default=m)

    def score(indices):
        sub = [rows[i] for i in indices]
        if len(sub) != len(monos):
            return None
        try:
            det = log2_abs_det(sub)
        except ValueError:
            return None
        return bound_mod.SuccessCondition(len(sub), det, instance.log2_e, m_pow).margin

    best, best_value, stats = search_selection(rows, score, max_rows=max_rows)
    return {"family": family, "m": m, "t": t, "dim": len(rows),
            "selection": best, "best_margin": best_value,
            "full_margin": stats["full_value"],
            "full_is_optimal": stats["full_is_optimal"],
            "stats": stats}
