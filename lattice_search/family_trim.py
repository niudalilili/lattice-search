"""BD 1999 sub-lattice trimming ("removing unhelpful polynomials").

Boneh-Durfee 1999 build a larger shift set and then DROP some of the x-shifts;
that is what turns their analysis into 1 - 1/sqrt(2).  This module gives the
lattice that knob, and MEASURES what it buys (spoiler: nothing here).

Shift set (identical convention to family_bd.gen_bd: both blocks carry
e^(m-k), so every row is a multiple of e^m at the true root):

    x-shift  (k, i)  x^i f^k e^(m-k),  0 <= i <= m-k
    y-shift  (k, j)  y^j f^k e^(m-k),  1 <= j <= t

Pivot map (the diagonal of family_bd / bd_det, not a geometric guess):

    x row (k, i)  ->  monomial (i+k, k)   height K = i+k
    y row (k, j)  ->  monomial (k, j+k)   height K = j+k

Trimming rule: keep an x-shift only when its height K is at or above the
height of the s-th surviving lane (drop the top 1 - s of the ladder); the
same for the y rows with s_y.  s = 1 is the untrimmed family.

WHY EVERY TRIM IS DEAD ON ARRIVAL (measured in tests/test_family_trim.py)
---------------------------------------------------------------------------
A row may only be dropped if its pivot monomial stops being a column, and a
column stops existing only when no kept row reaches it.  For this family
those are the same condition:

  * a kept row of height K1 > K always contains a monomial of height K
    (x^K1 carries (N+1)^(K1-K) copies of x^K, and by symmetry the same
    holds for the y side), so column K can only vanish when every row of
    height >= K is gone;
  * deleting a single row of height K leaves column K populated by the
    higher rows -> rows < cols -> not a lattice basis.

So the only trim that keeps rows == cols is "drop a whole top lane", which
is exactly the t = 0 family; with t >= 1 and s < 1 the trimmed set is always
wide (rows < cols).  That is the structural reason the sub-lattice knob
cannot move the boundary, and it is asserted in the tests.

API (identical to family_lin so both can be crossed in one loop):

    gen(N, e, m, t, s=1.0, s_y=None, **_) -> list[Shift]
    trim_info(m, t, s=1.0, s_y=None)      -> dict
    is_square(shifts, N, e, X, Y)         -> (bool, rows, cols)
    gen_square_only(...)                  -> list[Shift] | None
"""
from __future__ import annotations

from . import poly as P
from .bound import rsa_key_poly
from .model import Instance, Shift, build_matrix
from .shift import register

__all__ = ["gen", "trim_info", "lanes", "is_square", "gen_square_only",
           "drops_are_impossible", "lane_heights"]


def _x_rows(m):
    for k in range(m + 1):
        for i in range(m - k + 1):
            yield k, i, i + k


def _y_rows(m, t):
    for k in range(m + 1):
        for j in range(1, t + 1):
            yield k, j, j + k


def lanes(m, t):
    """Sorted distinct pivot heights of the untrimmed family."""
    ks = set()
    for _k, _i, K in _x_rows(m):
        ks.add(K)
    if t:
        for _k, _j, K in _y_rows(m, t):
            ks.add(K)
    return sorted(ks)


def lane_heights(m, t):
    """Height of every row, in generation order (diagnostics)."""
    return [(k, i, K) for k, i, K in _x_rows(m)] + \
           [(k, j, K) for k, j, K in _y_rows(m, t)]


def _threshold(all_lanes, s):
    n = len(all_lanes)
    if s >= 1.0:
        return all_lanes[0] - 1
    n_keep = max(1, int(round(s * n)))
    return all_lanes[-n_keep]


def trim_info(m, t, s=1.0, s_y=None):
    s_y = s if s_y is None else s_y
    L = lanes(m, t)
    kx, ky = _threshold(L, s), _threshold(L, s_y)
    return {
        "lanes": L,
        "K_min_x": kx,
        "K_min_y": ky,
        "n_x_rows": sum(1 for _k, _i, K in _x_rows(m) if K >= kx),
        "n_y_rows": sum(1 for _k, _j, K in _y_rows(m, t) if K >= ky),
    }


def _build(N, m, t, s, s_y):
    info = trim_info(m, t, s, s_y)
    kx, ky = info["K_min_x"], info["K_min_y"]
    f = rsa_key_poly(N)
    out = []
    for k in range(m + 1):
        fk = P.pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            if i + k >= kx:
                out.append(Shift(P.mul_mono(fk, i, 0), pe, "x"))
        for j in range(1, t + 1):
            if j + k >= ky:
                out.append(Shift(P.mul_mono(fk, 0, j), pe, "y"))
    return out


@register("bd_trim")
def gen(N, e, m, t, s=1.0, s_y=None, delta=None, verbose=False):
    """Trimmed BD family; s, s_y in (0, 1] = fraction of the lane ladder kept."""
    shifts = _build(N, m, t, s, s_y)
    return (shifts, trim_info(m, t, s, s_y)) if verbose else shifts


def is_square(shifts, N, e, X, Y):
    inst = Instance(N=N, e=e, delta=0.0, X=X, Y=Y)
    rows, monos = build_matrix(inst, shifts)
    return len(rows) == len(monos), len(rows), len(monos)


def gen_square_only(N, e, m, t, s=1.0, s_y=None, X=None, Y=None):
    """The shifts, or None when the trim broke rows == cols."""
    from math import isqrt
    sh = _build(N, m, t, s, s_y)
    X = 1 if X is None else X
    Y = 2 * isqrt(N) + 1 if Y is None else Y
    ok, _r, _c = is_square(sh, N, e, X, Y)
    return sh if ok else None


def drops_are_impossible(m, t):
    """For every lane K: is it still reached by a row of greater height?

    All True means no single-row drop can be balanced by dropping a column,
    so every proper trim of the untrimmed family is wide, not square.
    """
    out = []
    for K in range(m + 1):
        higher = any((i + k) > K for k in range(m + 1) for i in range(m - k + 1))
        out.append((K, higher))
    return out

