"""family_uvec -- BD 1999 in the (u, x, y) monomial basis WITH the k-threshold.

STATUS: NEGATIVE RESULT. This does not produce a square triangular basis, so it
cannot be used as a lattice. The obstruction is algebraic, not an implementation
bug -- see "Why it cannot be square" below. Kept as the auditable record of why
the (u,x,y) route does not rescue the construction on its own.

Confirmed substitution
----------------------
    u = x*y - 1        =>        f = x*(N+1) - u
    root (x0, u0) = (k, k*(p+q) - 1),  f(k, u0) = k*phi + 1 = e*d == 0 (mod e)

(family_lin originally used u = xy + 1, which leaves f = x(N+1) - u + 2 --
off by two. That is corrected here and pinned by tests.)

Shift set
---------
    x-shifts:  x^i * f^k * e^(m-k),   i = 0..m-k
    y-shifts:  y^j * f^k * e^(m-k),   j = 1..t,  k = floor(m/t)*j .. m

The row POLYNOMIALS are unchanged: BD wants x^i f^k == 0 mod e^m, and that is a
statement about the polynomial, not about the basis. What the (u,x,y) basis
changes is the COLUMN SET and each column weight (U^c X^a Y^b with U = X*Y).

Why it cannot be square (measured, this is the real finding)
-----------------------------------------------------------
In (u,x,y), f = x(N+1) - u gives

    x^i f^k = sum_{c=0..k} C(k,c) (N+1)^(k-c) (-1)^c u^c x^(k-c+i)
        -> a clean triangular block, pivot u^k x^i

which is exactly the u^k x^i column family. The x-block is fine.

The y-block is not. y^j f^k does NOT stay on the u^k y^j axis: multiplying out

    y^j f^k = sum_c C(k,c)(N+1)^(k-c)(-1)^c  u^c x^(k-c) y^j

so every y-row spills into the MIXED family u^c x^(a) y^j with a = 0..k. Those
mixed columns are not in {u^k x^i} U {u^k y^j}, and adding them makes the matrix
taller than it is wide:

    m   t   rows   distinct pivots   union(all support)
    3   1    11          11                 14
    4   1    16          16                 20
    4   2    19          19                 32
    5   2    27          27                 50

Pivots are distinct (so the rows are independent), but columns > rows under
EVERY column definition tried: the pivot set, the full support union, and the
union plus decoupled y columns (14/17, 20/24, 32/38, 50/56). A non-square
system has no determinant, hence no Howgrave-Graham margin.

Note that family_bd (the plain (x,y) basis) IS square: expanding u back into
x*y makes the mixed columns coincide with x-monomials already present. The
(u,x,y) basis is precisely what SPLITS them apart, so it loses squareness
unless the extra columns are removed by selecting a sublattice.

Conclusion: reaching 0.2929 needs the BD 1999 section 4 SUBLATTICE SELECTION --
choosing which of the mixed u^c x^a y^j columns to keep so that the retained
block is square and the dropped ones are provably dependent. That selection is
not implemented here, and guessing it would produce a lattice whose margin
cannot be trusted.
"""
import math

__all__ = ["build", "NonTriangularError", "column_set", "row_polys",
           "describe", "fk_ux", "u_bound", "column_census"]


class NonTriangularError(ValueError):
    """The shift set is not a square triangular basis in the (u,x,y) order."""


def u_bound(X, Y):
    """Range of u = x*y - 1 over the box |x| <= X, |y| <= Y."""
    return X * Y


def fk_ux(N, k):
    """f^k = (x*(N+1) - u)^k as {(c, a, b): coeff}; b is always 0."""
    cur = {(0, 0, 0): 1}
    for _ in range(k):
        nxt = {}
        for (c, a, b), v in cur.items():
            key = (c, a + 1, b)
            nxt[key] = nxt.get(key, 0) + v * (N + 1)
        for (c, a, b), v in cur.items():
            key = (c + 1, a, b)
            nxt[key] = nxt.get(key, 0) - v
        cur = {t: v for t, v in nxt.items() if v}
    return cur


def _rows_spec(m, t):
    """(kind, k, i, j) for every row, in documented order."""
    out = []
    for k in range(m + 1):
        for i in range(m - k + 1):
            out.append(("x", k, i, 0))
    if t > 0:
        base = int(math.floor(m / t))
        for j in range(1, t + 1):
            for k in range(base * j, m + 1):
                out.append(("y", k, 0, j))
    return out


def row_polys(N, m, t):
    """Sparse (u,x,y) polynomials: x^i f^k or y^j f^k."""
    polys = []
    for kind, k, i, j in _rows_spec(m, t):
        base = {(0, i, 0): 1} if kind == "x" else {(0, 0, j): 1}
        out = {}
        for (c1, a1, b1), v1 in base.items():
            for (c2, a2, b2), v2 in fk_ux(N, k).items():
                key = (c1 + c2, a1 + a2, b1 + b2)
                out[key] = out.get(key, 0) + v1 * v2
        polys.append({k2: v for k2, v in out.items() if v})
    return polys


def column_set(m, t):
    """The nominal columns {u^k x^i} U {u^k y^j} implied by the shift list."""
    cols = set()
    for kind, k, i, j in _rows_spec(m, t):
        cols.add((k, i, 0) if kind == "x" else (k, 0, j))
    return cols


def column_census(N, m, t):
    """(rows, distinct_pivots, union_of_all_support) for the report tables."""
    polys = row_polys(N, m, t)
    union = set()
    for p in polys:
        union |= set(p)
    return len(polys), len(set(max(p) for p in polys if p)), len(union)


def build(N, m, t, strict=True):
    """Run the triangularity check; raise unless square AND triangular.

    `strict=True` (the default) refuses anything that is not a proper basis,
    reporting the measured row/column counts. It never zero-pads.
    """
    if m < 0 or t < 0:
        raise ValueError("need m >= 0 and t >= 0")
    spec = _rows_spec(m, t)
    polys = row_polys(N, m, t)
    cols = sorted(column_set(m, t))
    colset = set(cols)

    problems = []
    for idx, (poly, (kind, k, i, j)) in enumerate(zip(polys, spec)):
        outside = sorted(set(poly) - colset)
        if outside:
            problems.append("row %d (%s k=%d i=%d j=%d): %d support(s) outside "
                            "the column set, e.g. %s"
                            % (idx, kind, k, i, j, len(outside), outside[:3]))
    if len(polys) != len(cols):
        problems.append("%d rows vs %d columns: not square" % (len(polys), len(cols)))

    pivots = []
    for poly in polys:
        inside = [c for c in poly if c in colset]
        pivots.append(max(inside) if inside else None)
    if len(set(p for p in pivots if p)) != len(pivots):
        problems.append("pivots are not distinct")

    if problems and strict:
        raise NonTriangularError("; ".join(problems[:3]))
    return polys, cols, pivots, spec


def describe(m, t):
    try:
        polys, cols, pivots, spec = build(101, m, t)
    except NonTriangularError as exc:
        rows, piv, union = column_census(101, m, t)
        return ("m=%d t=%d NON-TRIANGULAR rows=%d pivots=%d union=%d -- %s"
                % (m, t, rows, piv, union, str(exc)[:90]))
    return "m=%d t=%d rows=%d cols=%d SQUARE+TRIANGULAR" % (m, t, len(polys), len(cols))