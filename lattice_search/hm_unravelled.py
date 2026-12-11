"""Three-variable formal unravelled representation (candidate, not L3).

Variables are ``(u, x, y)`` with the intended substitution ``u = xy - 1``:

    f(x, y) = x*(N + 1 - y) + 1 = x*(N + 1) - u

Rows kept as formal polynomials:

    x-shift: x^i * f^k * e^(m-k),   k=0..m, i=0..m-k
    y-shift: y^j * f^k * e^(m-k),   k=0..m, j=1..t

This module deliberately does NOT claim to be Herrmann-May's published row set.
It provides a reproducible object for row-shape, rank and vanishing tests. A
literature reproduction requires row-by-row alignment and is tracked separately
in docs/CLAIMS.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import comb
from typing import Dict, Tuple

from . import lattice
from . import poly as P

__all__ = [
    "TriPoly", "TriRow", "f_formal", "row_polys", "build_matrix",
    "workspace_bounds", "evaluate", "to_bivariate", "census",
]

TriMono = Tuple[int, int, int]       # (u, x, y)
TriPoly = Dict[TriMono, int]


def _mul(p, q):
    out = {}
    for (c1, a1, b1), v1 in p.items():
        for (c2, a2, b2), v2 in q.items():
            key = (c1 + c2, a1 + a2, b1 + b2)
            out[key] = out.get(key, 0) + v1 * v2
    return {k: v for k, v in out.items() if v}


def _pow(p, n):
    out = {(0, 0, 0): 1}
    for _ in range(n):
        out = _mul(out, p)
    return out


def _mul_mono(p, du=0, dx=0, dy=0):
    return {(c + du, a + dx, b + dy): v for (c, a, b), v in p.items()}


@dataclass(frozen=True)
class TriRow:
    poly: TriPoly
    e_power: int
    tag: str


def f_formal(N):
    """f = x*(N+1) - u in the formal ring Z[u,x,y]."""
    return {(0, 1, 0): N + 1, (1, 0, 0): -1}


def row_polys(N, m, t):
    """Candidate unravelled rows in the formal (u,x,y) basis."""
    if m < 0 or t < 0:
        raise ValueError("need m >= 0 and t >= 0")
    f = f_formal(N)
    out = []
    for k in range(m + 1):
        fk = _pow(f, k)
        pe = m - k
        for i in range(m - k + 1):
            out.append(TriRow(_mul_mono(fk, dx=i), pe, "x"))
        for j in range(1, t + 1):
            out.append(TriRow(_mul_mono(fk, dy=j), pe, "y"))
    return out


def workspace_bounds(X, Y):
    """(X, Y, U) with U = X*Y + 1 bounding u = xy - 1."""
    return X, Y, X * Y + 1


def build_matrix(rows, X, Y, U=None, e=None):
    """Scaled integer matrix in columns (u^c x^a y^b), plus column list.

    ``e`` folds each row's e_power into the row. When omitted, shape/rank are
    still well-defined (a nonzero e only scales rows), but determinants are not
    comparable with a real instance.
    """
    U = X * Y + 1 if U is None else U
    monos = sorted({mono for r in rows for mono in r.poly})
    idx = {mono: i for i, mono in enumerate(monos)}
    M = []
    for row in rows:
        vec = [0] * len(monos)
        epow = 1 if e is None else pow(e, row.e_power)
        for (c, a, b), coeff in row.poly.items():
            vec[idx[(c, a, b)]] = coeff * (U ** c) * (X ** a) * (Y ** b) * epow
        M.append(vec)
    return M, monos


def evaluate(poly, u0, x0, y0):
    return sum(coeff * (u0 ** c) * (x0 ** a) * (y0 ** b)
               for (c, a, b), coeff in poly.items())


def to_bivariate(poly):
    """Substitute u = xy - 1, expanding to {(i,j): coeff} in (x,y)."""
    out = {}
    for (c, a, b), coeff in poly.items():
        # (xy - 1)^c x^a y^b
        for k in range(c + 1):
            xi = a + k
            yi = b + k
            term = coeff * comb(c, k) * ((-1) ** (c - k))
            out[(xi, yi)] = out.get((xi, yi), 0) + term
    return {m: v for m, v in out.items() if v}


def census(N, e, m, t, X, Y):
    """Measured rows/cols/rank/kind for the formal matrix."""
    rows = row_polys(N, m, t)
    M, monos = build_matrix(rows, X, Y, e=e)
    info = lattice.analyze_basis(M)
    return {
        "rows": info.rows,
        "cols": info.cols,
        "rank": info.rank,
        "kind": info.kind,
        "det_kind": info.det_kind,
        "log2_det": info.log2_det,
        "rows_data": rows,
        "monos": monos,
    }
