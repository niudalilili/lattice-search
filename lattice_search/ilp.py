"""ILP-style shift selection for the lattice search (docs/施工文档.md §4.7).

Choose a subset of shift rows and compare the Howgrave-Graham margin. Two
searches are provided:

* :func:`search_selection` keeps the historical square-only constraint. It is
  retained for regression and must not be used to claim that rectangular
  sub-lattices are impossible.
* :func:`search_rank_selection` allows any independent row subset, including
  rows < columns, and uses the exact Gram covolume through the caller's score.

The exhaustive rank search is small-instance only. A cap hit returns
``complete=False``; that result is an observation, not a proof.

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
           'search_rank_selection', 'search_by_rank', 'ilp_shift_selection']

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


def search_rank_selection(rows, score, max_rows=MAX_ROWS,
                          max_evaluations=200_000, target_rank=None):
    """Enumerate independent subsets of ONE fixed size.

    HH margins of different ranks are not comparable: the right-hand side is
    m*log(e), while the dimension-dependent LLL term changes. The old API
    maximised margin across ranks and therefore always preferred a tiny
    one- or two-row "basis". ``target_rank`` makes the comparison apples to
    apples.

    ``target_rank=None`` evaluates only the full row set (no subset claim).
    ``score(indices)`` must return None for dependent/singular selections.
    """
    n_rows = len(rows)
    n_cols = len(rows[0]) if rows else 0
    target = n_rows if target_rank is None else int(target_rank)
    if target < 1 or target > n_rows:
        raise ValueError(f'target_rank={target} outside 1..{n_rows}')
    full = tuple(range(n_rows))
    full_value = score(full) if target == n_rows else None
    stats = {
        "rows": n_rows, "cols": n_cols, "target_rank": target,
        "evaluated": 1 if target == n_rows else 0,
        "feasible": 1 if full_value is not None else 0,
        "full_value": full_value, "full_is_optimal": None,
        "complete": True, "reason": "",
    }
    if n_rows > max_rows:
        stats["complete"] = False
        stats["full_is_optimal"] = False
        stats["reason"] = "too many rows for exhaustive search"
        return list(full), full_value, stats

    best, best_value = (list(full), full_value) if target == n_rows else ([], None)
    count = 0
    for combo in combinations(range(n_rows), target):
        if count >= max_evaluations:
            stats["complete"] = False
            stats["reason"] = "evaluation cap reached"
            break
        count += 1
        stats["evaluated"] += 1
        value = score(combo)
        if value is None:
            continue
        stats["feasible"] += 1
        if best_value is None or value > best_value:
            best, best_value = list(combo), value
    stats["full_is_optimal"] = sorted(best) == list(full)
    if not stats["reason"]:
        stats["reason"] = "exhaustive"
    if best_value is None:
        stats["complete"] = False
        stats["reason"] = "no full-rank selection at target rank"
    return best, best_value, stats


def search_by_rank(rows, score, ranks, max_evaluations=20_000):
    """Search several fixed target ranks; returns {rank: (best, value, stats)}.

    Margins are only compared inside a rank. Cross-rank tables must show the
    rank column and must not declare a winner by margin alone.
    """
    out = {}
    for rank in sorted(set(int(r) for r in ranks)):
        out[rank] = search_rank_selection(
            rows, score, max_evaluations=max_evaluations, target_rank=rank)
    return out


def ilp_shift_selection(instance, m, t, family="bd_sublattice", log2e=None,
                        max_rows=MAX_ROWS, max_evaluations=20_000,
                        target_rank=None):
    """Run the 0-1 selection on one (m, t) of a registered family.

    The score is the Howgrave-Graham margin computed from the SAME integer
    matrix the runner uses (exact determinant via lattice.log2_abs_det), so the
    comparison "ILP subset vs the full family" is apples to apples.
    Returns a dict with best/full margins, the selection and its stats.
    """
    from . import shift as shift_mod, bound as bound_mod
    from .lattice import analyze_basis
    from .model import build_matrix

    shifts = list(shift_mod.generate(family, instance.N, instance.e, m=m, t=t))
    rows, monos = build_matrix(instance, shifts)
    m_pow = max((s.e_power for s in shifts), default=m)

    def score(indices):
        sub = [rows[i] for i in indices]
        info = analyze_basis(sub) if sub else None
        if info is None or not info.usable:
            return None
        return bound_mod.SuccessCondition(
            info.dim, info.log2_det, instance.log2_e, m_pow).margin

    best, best_value, stats = search_rank_selection(
        rows, score, max_rows=max_rows, max_evaluations=max_evaluations,
        target_rank=target_rank)
    full_info = analyze_basis(rows) if rows else None
    best_info = analyze_basis([rows[i] for i in best]) if best else None
    return {"family": family, "m": m, "t": t, "dim": len(rows),
            "selection": best, "best_margin": best_value,
            "full_margin": stats["full_value"],
            "full_is_optimal": stats["full_is_optimal"],
            "full_kind": None if full_info is None else full_info.kind,
            "best_kind": None if best_info is None else best_info.kind,
            "best_rank": None if best_info is None else best_info.rank,
            "stats": stats}
