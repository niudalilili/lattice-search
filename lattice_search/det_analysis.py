"""Determinant analysis: the analytic det(L) used by quality gate G1.

Analysis-layer module. It answers three questions about a shift family, in order:

1. Is the family triangular under some monomial order?   -> triangular_structure
2. What is det(L) if it is (product along the diagonal)?  -> log2_det_analytic
3. Does that agree with the determinant of the matrix     -> compare_det / gate_g1
   that model.build_matrix actually builds?

Why this matters (docs/施工文档.md section 7, G1): everywhere else we print
log2(det) from lattice.log2_abs_det. That number is right for any square matrix,
but it says nothing about whether the closed form derived by hand on paper is
right. When the triangular assumption behind the hand computation is false, the
number computed from the diagonal is simply not the determinant -- silently, in the
same units -- and every delta_max / margin derived from it is wrong by that gap.
compare_det makes the gap measurable, so G1 stops being a spot check and becomes
an assertion.

Floats only, deliberately. In a real BD run (1024-bit e, m=4, t=1) the determinant
is about 2^42000; neither a float nor a log-domain sum can be exact at that size.
The analysis therefore lives entirely in log2 and the guarantee is comparative:
both sides accumulate over the *same* multiplicand set, so they stay consistent
with each other far beyond their absolute precision. The absolute error of either
number is about one ulp per term, i.e. ~2^-52 * log2(det) bits -- under 1e-8 bits
for a 2^42000 determinant. Enough to say the closed form is right to a part in
10^12, not enough to say it is 2 ulp off. For that, flint_exact_log2_det gives the
exact integer determinant.

Contract (docs/施工文档.md section 4.4, model.py):

    M[r][mono] = coeff * X**i * Y**j * e**e_power,   mono = x^i y^j

so the column weight of monomial x^i y^j is X^i Y^j and the analytic determinant is
the product of (coeff * weight * e**e_power) along the pivot chain, with no
renormalisation anywhere. That property is what the tests check.
"""
import math

from . import lattice as _lattice
from .model import Shift, build_matrix as _build_matrix

__all__ = [
    "NON_TRIANGULAR",
    "G1NotApplicable",
    "triangular_structure",
    "log2_det_analytic",
    "det_analytic",
    "compare_det",
    "gate_g1",
    "g1_report",
    "require_g1",
    "order_candidates",
    "flint_exact_log2_det",
    "_history_diagnostic",
    "exact_det_bareiss",
]

# float("nan"), not 0.0: a value saying "there is no triangular structure here"
# must be unusable by accident; 0.0 would be a perfectly plausible determinant.
NON_TRIANGULAR = float("nan")


class G1NotApplicable(AssertionError):
    """require_g1 on a family with no triangular structure: G1 cannot be checked."""


def _normalize_order(order):
    """Validate a monomial order: None, a callable key, a permutation, or a weighted dict."""
    if order is None or callable(order):
        return order
    if isinstance(order, dict):
        for k, v in order.items():
            if isinstance(k, bool) or not isinstance(k, int) or k < 0:
                raise ValueError("order dict keys must be variable powers (int >= 0), got %r" % (k,))
            if isinstance(v, bool) or not isinstance(v, (int, float)):
                raise ValueError("order dict values must be numbers, got %r" % (v,))
        return order
    if isinstance(order, (str, bytes)):
        order = tuple(order)
    try:
        axes = tuple(order)
    except TypeError:
        raise ValueError("unsupported monomial order: %r" % (order,)) from None
    if not axes:
        raise ValueError("order must name at least one axis")
    if len(set(axes)) != len(axes):
        raise ValueError("order has repeated axes: %r" % (axes,))
    for a in axes:
        if a not in (0, 1, "x", "y"):
            raise ValueError("bad axis %r in order; use 0/x or 1/y" % (a,))
    return axes


def _sort_key(order):
    """monomial (i, j) -> sort key; ascending key = leading monomial.

    A permutation of the axes ("xy", "yx") is lexicographic. A dict is a
    *weighted* order: key = sum(v[k] * (i**k + j**k)). A callable is used as-is.
    """
    if callable(order):
        return order
    if isinstance(order, dict):
        def weighted(m):
            i, j = m
            return sum(c * (i ** k + j ** k) for k, c in order.items())
        return weighted
    return tuple


def order_candidates():
    """The monomial orders tried, in this order, when order is None.

    ("x", "y") is listed first explicitly so the default trial order does not
    quietly change if this list is edited later.
    """
    return [
        ("x", "y"),           # lex, x major (identical to plain (i, j))
        ("y", "x"),           # lex, y major
        {0: 1, 1: 0},         # graded, y broken first (degrevlex-like)
        {0: 0, 1: 1},         # compare by y only
        {0: 1, 1: -1},        # left-to-right diagonals
        {0: -1, 1: 0},        # x descending: constant terms first
    ]


def _sort_columns(monos, order):
    """Column indices of monos in *order*; ties broken by the monomial itself."""
    if callable(order):
        return sorted(range(len(monos)), key=lambda c: (order(monos[c]), monos[c], c))
    if isinstance(order, dict):
        def wkey(c):
            i, j = monos[c]
            w = sum(co * (i ** k + j ** k) for k, co in order.items())
            return (w, monos[c], c)
        return sorted(range(len(monos)), key=wkey)
    return sorted(range(len(monos)), key=lambda c: (tuple(monos[c]), c))


def _row_span(row):
    """(first nonzero column, last nonzero column) or None for a zero row."""
    lo = hi = -1
    for c, v in enumerate(row):
        if v:
            if lo < 0:
                lo = c
            hi = c
    if lo < 0:
        return None
    return (lo, hi)


def _claimable(res, dense, claimed):
    """First unclaimed row holding a nonzero in column c, or -1.

    `res` is the placeholder row index: the caller passes the row that the
    structural span rule says must own this column, and the function reports
    whether the *matrix* agrees with that claim.
    """
    n = len(dense)
    c = res
    for r in range(n):
        if claimed[r]:
            continue
        if dense[r][c]:
            return r
    return -1


def _support_matrix(shifts):
    """(rows, monos) of raw integer coefficients -- model.build_matrix without X/Y/e."""
    monos = sorted({m for s in shifts for m in s.poly})
    rows = []
    for s in shifts:
        row = []
        for m in monos:
            row.append(int(s.poly.get(m, 0)))
        rows.append(row)
    return rows, monos


def _lead_columns(dense, monos, order_cols):
    """row -> leading column (index into the order-sorted columns); zero_rows counted.

    The leading monomial of a row is the largest monomial it contains *in the
    given order*, and the columns are already sorted by that order, so the
    leading column is the last nonzero column of the order-sorted row.
    """
    lead = []
    zero_rows = 0
    for row in dense:
        wid = len(row)
        last = 0
        found = 0
        for c in range(wid):
            if row[c]:
                found = found + 1
                last = c
        if found == 0:
            zero_rows = zero_rows + 1
        lead.append(last)
    return lead, zero_rows

def _row_flags(dense):
    """1 for each row that holds at least one nonzero, else 0."""
    flags = []
    for row in dense:
        has = 0
        for v in row:
            if v:
                has = 1
        flags.append(has)
    return flags

def _first_nonzero_from(row, start):
    """Index of the first nonzero at or after start, or -1."""
    hit = -1
    for c in range(start, len(row)):
        if row[c]:
            hit = c
            break
    return hit


def _propagate(work, claimed, rank, r):
    """Clear row r of every claimed column using the row that pivoted there."""
    row = work[r]
    for m in range(len(row)):
        if claimed[m] != 1:
            continue
        p = rank[m]
        if p == r:
            continue
        pivot_row = work[p]
        if pivot_row[m]:
            row[m] = 0
    return row


def _walk_columns(dense, lead, has_row, width, n):
    """status: ok / empty / multi / notlead / short.

    Highest monomial first: the row whose leading monomial is that monomial owns
    it; the family is triangular when every row is used exactly once and no two
    rows claim the same leading monomial.
    """
    work = []
    for row in dense:
        work.append(list(row))
    claimed = []
    rank = []
    for m in range(width):
        claimed.append(0)
        rank.append(0)
    used = []
    for r in range(n):
        used.append(0)
    groups = []
    for pos in range(width):
        hitters = []
        for r in range(n):
            own = (has_row[r] == 1) and (used[r] == 0) and (lead[r] == pos)
            if own:
                hitters.append(r)
        groups.append(hitters)
    status = "ok"
    for pos in range(width):
        hitters = groups[pos]
        if len(hitters) == 0:
            status = "empty"
        if len(hitters) > 1:
            status = "multi"
    if status != "ok":
        return status, claimed, rank, used
    for pos in range(width):
        pick = groups[pos][0]
        claimed[pos] = 1
        rank[pos] = pick
        used[pick] = 1
        _propagate(work, claimed, rank, pick)
    return status, claimed, rank, used

def _structure_rows(n, lead, monos, order_cols):
    """[(row, pivot monomial)] for a verified leading-monomial map."""
    out = []
    for row in range(n):
        out.append((row, monos[order_cols[lead[row]]]))
    return out

def _history_diagnostic(shifts, order=None):
    """Why triangular_structure refused: the first column with more than one holder."""
    order = _normalize_order(order)
    if order is None:
        picks = []
        for cand in order_candidates():
            if triangular_structure(shifts, cand) is not None:
                picks.append(cand)
        if len(picks) > 0:
            return None
        cands = order_candidates()
        order = cands[0]
    rows, monos = _support_matrix(shifts)
    n = len(rows)
    width = len(monos)
    if n != width:
        return {"row": -1, "col": -1, "holders": [],
                "reason": "not square: %d rows vs %d monomials" % (n, width)}
    order_cols = _sort_columns(monos, order)
    dense = []
    for r in range(n):
        row = []
        for c in order_cols:
            row.append(rows[r][c])
        dense.append(row)
    lead, _zero_rows = _lead_columns(dense, monos, order_cols)
    has_row = _row_flags(dense)
    work = []
    for row in dense:
        work.append(list(row))
    claimed = []
    rank = []
    used = []
    for m in range(width):
        claimed.append(0)
        rank.append(0)
    for r in range(n):
        used.append(0)
    for pos in range(width):
        live = []
        for r in range(n):
            if has_row[r] == 0:
                continue
            if used[r] == 1:
                continue
            if lead[r] != pos:
                continue
            if _first_nonzero_from(work[r], pos) == pos:
                live.append(r)
        if len(live) > 1:
            real = order_cols[pos]
            mono = monos[real]
            note = "column x^%d y^%d still has %d live nonzeros" % (mono[0], mono[1], len(live))
            return {"row": live[0], "col": real, "holders": live, "reason": note}
        if len(live) == 1:
            pick = live[0]
            claimed[pos] = 1
            rank[pos] = pick
            used[pick] = 1
            _propagate(work, claimed, rank, pick)
    return None


def triangular_structure(shifts, order=None, _allow_flip=True):
    """[(row_index, pivot_monomial)] if triangular under *order*, else None.

    row_index indexes `shifts` (the same row order build_matrix uses); the list is
    sorted by row. pivot_monomial is that leading monomial under *order* and, when
    the answer is not None, is exactly the entry the diagonal product needs.

    A family is triangular in an order when the rows can be read as a pivot chain:
    each row has a leading monomial under that order, no two rows share one, and
    elimination (highest monomial first) never leaves a live nonzero under an
    already used leading monomial. Then and only then is det the product of the
    diagonal entries.

    Returns None (never raises) for a degenerate family: dependent rows, a column
    with no pivot, rectangular shifts (not a basis), or no triangular structure in
    this order. Raises ValueError only for a malformed *order*, a caller error
    rather than a property of the family.

    order: a permutation of axes, e.g. ("x", "y") or (0, 1); a dict of variable
    power -> coefficient (a weighted order); or a callable (i, j) -> key with
    ascending key = leading. None tries order_candidates(), because triangular
    only ever means triangular-relative-to-an-order.
    """
    order = _normalize_order(order)
    if order is None:
        found = []
        for cand in order_candidates():
            tri = triangular_structure(shifts, cand)
            if tri is not None:
                found.append(tri)
        if len(found) > 0:
            return found[0]
        return None
    rows, monos = _support_matrix(shifts)
    n = len(rows)
    width = len(monos)
    if n == 0:
        return []
    if n != width:
        return None        # rectangular or ragged: a shift table is not a basis
    order_cols = _sort_columns(monos, order)
    keyed = []
    for c in order_cols:
        keyed.append(monos[c])
    dense = []
    for r in range(n):
        row = []
        for c in order_cols:
            row.append(rows[r][c])
        dense.append(row)
    # Fast, unambiguous path: the pivot of a row is its first nonzero column,
    # and the table is (lower) triangular iff the pivots are distinct and no row
    # has an entry left of its own pivot. This is the definition; the elimination
    # walk below only has to cover the exotic orders that this misses.
    piv = []
    for r in range(n):
        first = None
        for c in range(width):
            if dense[r][c]:
                first = c
                break
        piv.append(first)
    if all(p is not None for p in piv) and len(set(piv)) == n:
        lower = True
        for r in range(n):
            for c in range(piv[r]):
                if dense[r][c]:
                    lower = False
                    break
            if not lower:
                break
        if lower:
            return [(r, keyed[piv[r]]) for r in range(n)]

    lead, zero_rows = _lead_columns(dense, monos, order_cols)
    status, claimed, rank, used = _walk_columns(dense, lead, _row_flags(dense), width, n)
    ok = (zero_rows == 0) and (status == "ok")
    if not ok:
        # Reversing the row order turns a lower-triangular table into an
        # upper-triangular one; both have a diagonal-product determinant, so a
        # family listed bottom-up must not be rejected. Retry once, then map the
        # pivots back to the caller's row indices.
        if _allow_flip and len(shifts) > 1:
            back = triangular_structure(list(reversed(shifts)), order,
                                        _allow_flip=False)
            if back is not None:
                n_rev = len(shifts)
                flipped = [(n_rev - 1 - r, m) for r, m in back]
                return sorted(flipped, key=lambda pair: pair[0])
        return None
    out = []
    for r in range(n):
        out.append((r, keyed[lead[r]]))
    return out

def log2_det_analytic(instance, shifts, order=None):
    """log2 det(L) from the diagonal, when the family is triangular under *order*.

    det = prod over rows of (coeff * X**i * Y**j * e**e_power), with (i, j) the
    row pivot monomial. Accumulated in log2 so nothing overflows: a real BD
    determinant is ~2^42000 while e**m alone is already ~2^10240.

    Returns float(nan) (= NON_TRIANGULAR) when no triangular structure is found.
    It does NOT fall back to the numeric determinant: keeping the hand computation
    and the code result independent is the entire point, so a silent fallback
    would make every G1 pass trivially.

    order=None tries order_candidates() and uses the first order that yields a
    triangular structure; pass an explicit order to pin it.
    """
    if not shifts:
        return 0.0
    tri = triangular_structure(shifts, order)
    if tri is None:
        return NON_TRIANGULAR
    log2_X = math.log2(instance.X)
    log2_Y = math.log2(instance.Y)
    log2_e = instance.log2_e
    det = det_analytic(instance, shifts)
    if det is None:
        return NON_TRIANGULAR
    if det == 0:
        return float("-inf")   # numerically 0: the family is degenerate
    return _lattice.log2_int(det)


def _structure_with_symmetry(shifts, order=None):
    """[(-1, mono)] when the lattice is a diagonal reflection of a triangular one."""
    mirrored = [Shift({(j, i): c for (i, j), c in s.poly.items()}, s.e_power, s.tag)
                for s in shifts]
    tri = triangular_structure(mirrored, order)
    if tri is None:
        return None
    return [(-1, mono) for (_r, mono) in tri]




def symmetric_structure(shifts):
    """[(-1, mono)] if the family is triangular only after swapping x and y.

    The swap is a diagonal scaling diag(X^-i Y^-j), so it multiplies the
    determinant by (Y/X)**sum(i - j) over the mirrored diagonal -- which is exactly
    what det_analytic recomputes on the mirrored family. Returns None when the
    family is triangular as-is (nothing to mirror) or not triangular at all.
    """
    if not shifts:
        return []
    if triangular_structure(shifts) is not None:
        return None
    mirrored = [Shift({(j, i): c for (i, j), c in s.poly.items()}, s.e_power, s.tag)
                for s in shifts]
    tri = triangular_structure(mirrored)
    if tri is None:
        return None
    return [(-1, mono) for (_r, mono) in tri]


def det_analytic(instance, shifts, order=None):
    """The same determinant as an exact integer -- toy families only.

    Exact Python ints, so it is a genuine G1 witness whenever the determinant
    still fits in memory. Returns None when the family is not triangular. A real
    BD instance would need ~2^42000 bits; do not call it there.
    """
    if not shifts:
        return 1
    src = list(shifts)
    unmirror = {}
    tri = triangular_structure(src, order)
    care = order is None and tri is None
    if care:
        sym = symmetric_structure(src)
        if sym is not None:
            tri = sym
            src = [Shift({(j, i): c for (i, j), c in s.poly.items()},
                         s.e_power, s.tag) for s in shifts]
    if tri is None:
        return None
    det = 1
    e = instance.e
    for r, mono in tri:
        s = src[r]
        c = s.poly.get(mono)
        if not c:
            return None
        i, j = mono
        part = c * instance.X ** i * instance.Y ** j * pow(e, s.e_power)
        det = det * part
    return abs(det)


def _is_finite(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    return x == x and x not in (float("inf"), float("-inf"))


def _analytic_and_flag(instance, shifts, order):
    """(log2 diagonal determinant, triangular?) without re-scanning the structure."""
    tri = triangular_structure(shifts, order) if shifts else []
    if tri is None:
        return NON_TRIANGULAR, False
    log2_X = math.log2(instance.X)
    log2_Y = math.log2(instance.Y)
    log2_e = instance.log2_e
    total = 0.0
    for r, mono in tri:
        shift = shifts[r]
        c = shift.poly.get(mono)
        if not c:
            return NON_TRIANGULAR, False
        i, j = mono
        total += math.log2(abs(c)) + i * log2_X + j * log2_Y + shift.e_power * log2_e
    return total, True


def compare_det(instance, shifts, tol=1e-6, order=None):
    """(analytic, numeric, diff) for log2 det(L); diff = analytic - numeric.

    numeric comes from lattice.log2_abs_det(model.build_matrix(...)), so it does
    not know or care about the triangular structure -- independent by construction.

    diff is None when the family is not triangular (analytic is then
    NON_TRIANGULAR) or when the numeric determinant is unavailable; a nan could
    otherwise masquerade as a number. Callers that need a plain float should test
    math.isfinite first; gate_g1 and g1_report already do.

    tol is a *relative* tolerance (see g1_report): with determinants of ~2^5000 an
    absolute 1e-6 means nothing.
    """
    analytic, _triangular = _analytic_and_flag(instance, shifts, order)
    numeric = float("nan")
    try:
        rows, _monos = _build_matrix(instance, shifts)
        numeric = _lattice.log2_abs_det(rows)
    except ValueError:
        numeric = float("nan")   # not square / ragged: no determinant exists
    if not _is_finite(analytic) or not _is_finite(numeric):
        return analytic, numeric, None
    return analytic, numeric, analytic - numeric


def g1_report(instance, shifts, tol=1e-6, order=None):
    """gate_g1 plus everything needed to write the experiment record (section 5).

    status is one of
      PASS                -- triangular and the two determinants agree to tol
      MISMATCH            -- triangular, but they disagree: the closed form is wrong
      NOT-TRIANGULAR      -- no diagonal-product determinant exists; whatever bound
                             was derived from that assumption is unverified
      NUMERIC-DEGENERATE  -- the numeric determinant is -inf (singular / zero)
    """
    analytic, numeric, diff = compare_det(instance, shifts, tol=tol, order=order)
    triangular = _is_finite(analytic)
    degenerate = not _is_finite(numeric)
    if not triangular:
        status, rel = "NOT-TRIANGULAR", float("inf")
    elif degenerate:
        status, rel = "NUMERIC-DEGENERATE", float("inf")
    else:
        denom = max(abs(analytic), abs(numeric), 1.0)
        rel = abs(diff) / denom
        status = "PASS" if rel <= tol else "MISMATCH"
    return {
        "dim": len(shifts),
        "analytic": analytic,
        "numeric": numeric,
        "diff": diff,
        "rel": rel,
        "tol": tol,
        "triangular": triangular,
        "status": status,
        "ok": status == "PASS",
    }


def gate_g1(instance, shifts, tol=1e-6, order=None) -> bool:
    """True iff the analytic (hand) det and the numeric det agree to *tol* relative.

    False when the family is not triangular -- exactly the failure mode G1 exists
    to catch: the family changed shape and the closed form no longer describes it.
    Use g1_report for the reason and require_g1 to raise.
    """
    return g1_report(instance, shifts, tol=tol, order=order)["ok"]


def require_g1(instance, shifts, tol=1e-6, order=None):
    """Raise unless G1 passes. Put this in front of anything that publishes a bound.

    The two failure modes are kept apart: a family with no triangular structure
    cannot be hand-checked at all, so G1 is *not applicable* (the bound was likely
    never justified); a triangular family whose determinants disagree is a hard
    bug in the analytic formula.
    """
    rep = g1_report(instance, shifts, tol=tol, order=order)
    if rep["status"] == "NOT-TRIANGULAR":
        raise G1NotApplicable(
            "G1 not applicable: no triangular structure for dim=%d under any "
            "candidate order, so no diagonal-product determinant describes this "
            "lattice. numeric log2 det = %r" % (rep["dim"], rep["numeric"]))
    if not rep["ok"]:
        raise AssertionError(
            "G1 FAILED (%s): analytic=%r numeric=%r diff=%r rel=%.3e > tol=%.1e"
            % (rep["status"], rep["analytic"], rep["numeric"], rep["diff"],
               rep["rel"], tol))
    return rep


def exact_det_bareiss(M):
    """Exact integer determinant, fraction-free Bareiss elimination."""
    n = len(M)
    if n == 0:
        return 1
    a = [list(row) for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = -1
            for r in range(k + 1, n):
                if a[r][k]:
                    swap = r
                    break
            if swap < 0:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        akk = a[k][k]
        ak = a[k]
        for i in range(k + 1, n):
            ai = a[i]
            aik = ai[k]
            for j in range(k + 1, n):
                ai[j] = (ai[j] * akk - aik * ak[j]) // prev
        prev = akk
        for i in range(k + 1, n):
            a[i][k] = 0
    if n == 1:
        return a[0][0]
    return sign * a[n - 1][n - 1]


def flint_exact_log2_det(rows):
    """Exact log2 |det| via python-flint fmpz_mat.det (no float error at all).

    Not used by the gates -- a 2^42000 determinant is not something to compute
    casually -- but it is the absolute reference: given the same matrix it returns
    the exact integer determinant. Raises ImportError when python-flint is absent
    and ValueError for a non-square or ragged matrix, mirroring
    lattice.log2_abs_det.
    """
    from flint import fmpz_mat  # local import: optional dependency

    n = len(rows)
    if n == 0:
        return 0.0
    for row in rows:
        if len(row) != n:
            raise ValueError("flint_exact_log2_det needs a square matrix: %d rows, "
                             "and a row of width %d" % (n, len(row)))
    M = fmpz_mat([[int(x) for x in row] for row in rows])
    d = int(M.det())
    return _lattice.log2_int(d)
