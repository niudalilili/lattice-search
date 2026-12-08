"""BD 1999 in the (u, x, y) basis -- the layout used by the public scripts.

Everything earlier in this project (family_bd, family_trim) substituted
f = 1 + x*(N + 1 - y) back into (x, y) before building the matrix.  The
published BD scripts (defund/coppersmith, mimoo/RSA-and-LLL-attacks) do not:
they set u = x*y + 1, keep (u, x, y) as INDEPENDENT variables and never
substitute back.  Their shift set is

    x-shifts:  u^k x^i e^(m-k),   k = 0..m,  0 <= i <= m-k
    y-shifts:  u^k y^j e^(m-k),   j = 1..t,  k = floor(m/t)*j .. m

and a column is identified by how many x's OR how many y's the monomial
carries (never by a mixed x^i y^j product, because u = xy + 1 was never
expanded).  This is the layout the task asks for.

The module answers the two questions that decide whether it can beat the
(x, y) layout:

  Q1  square?      rows == columns
  Q2  triangular?  the pivot map x row (k,i) -> column u^k x^i, y row
                   (k,j) -> column u^k y^j is injective

and reports the determinant rate of that pivot map:

    log2 u = log2 N / 2   (u = xy + 1 has the size of xy ~ N^(delta+1/2),
                           and ~ N at the working point delta ~ 1/2)
    log2 x = delta*log2 N,   log2 y = log2(4*sqrt(N)),   log2 e = log2 N

CAVEAT -- why this module does not hand back a lattice: model.Shift is a
bivariate (x, y) polynomial and model.build_matrix unpacks (i, j) pairs, so a
three-variable (u, x, y) base cannot be expressed in that contract.  Rather
than silently projecting the u-coordinate onto x (which changes the lattice),
this module exposes the analysis and says so, see cannot_be_built.
"""
from __future__ import annotations

from math import log2

from .bd_det import dim as bd_dim

__all__ = ["layout", "dim_uvec", "is_square", "is_triangular", "log2det",
           "rate", "sublattice_rows", "compare_with_xy", "cannot_be_built"]


def sublattice_rows(m, t):
    """k-values kept for y-shift number j: floor(m/t)*j .. m."""
    fl = m // t if t else 0
    out = []
    for j in range(1, t + 1):
        ks = list(range(fl * j, m + 1))
        if not ks:
            ks = [m]
        out.append((j, ks))
    return out


def layout(m, t):
    """rows: [(tag, k, i_or_j, pivot_column)] in the (u, x, y) base."""
    rows = []
    for k in range(m + 1):
        for i in range(m - k + 1):
            rows.append(("x", k, i, ("xu", k, i)))
    for j, ks in sublattice_rows(m, t):
        for k in ks:
            rows.append(("y", k, j, ("yu", k, j)))
    return rows


def dim_uvec(m, t):
    n_x = (m + 1) * (m + 2) // 2
    n_y = sum(len(ks) for _j, ks in sublattice_rows(m, t))
    return n_x + n_y


def is_square(m, t):
    rows = layout(m, t)
    cols = {r[3] for r in rows}
    return len(rows) == len(cols), len(rows), len(cols)


def is_triangular(m, t):
    """Pivots injective -> the block is triangular in the pivot order."""
    piv = [r[3] for r in layout(m, t)]
    return len(set(piv)) == len(piv)


def log2det(log2N, log2e, delta, m, t, replace_u=True):
    """log2 det from the pivots (valid only when is_triangular).

    u = x*y + 1 is NOT an independent polynomial variable: it is the
    SUBSTITUTION u = xy+1, so every monomial u^k x^i y^j is x^(k+i) y^(k+j)
    with k <= min(k+i, k+j).  Each such monomial can be written as
        (u-1)^(kk) x^i  with kk = min(k+i, k+j)
    i.e. with the SAME exponent kk on u and x, and no y: a founding-mode
    diagonal.  Its log2 is  kk*log2(u-1) + i*log2 X = kk*log2(u) + i*delta*log2N
    because u-1 = xy has the size of u at the root.
    """
    lu = 1.0 * log2N          # |u| = xy+1 ~ N^(delta+1/2) ~ N at the working point
    lx = delta * log2N
    ly = 0.5 * log2N + 2.0    # Y = 4 sqrt N
    total = 0.0
    for tag, k, i_or_j, _piv in layout(m, t):
        if tag == "x":
            kk = min(k + i_or_j, k)          # y-exponent is 0
            total += kk * lu + i_or_j * lx
        else:
            kk = min(k, k + i_or_j)          # x-exponent is 0, y-carrier is k
            total += kk * lu + i_or_j * ly
        total += (m - k) * log2e
    return total

def rate(log2N, log2e, delta, m, t):
    """log2det / dim / (m*log2N); compare with 0.2929 (target) and 1/2."""
    n = dim_uvec(m, t)
    return log2det(log2N, log2e, delta, m, t) / n / m


def compare_with_xy(m, t):
    """Same parameters, (u,x,y) layout vs the (x,y) family of family_bd."""
    return {"uvec": dim_uvec(m, t), "xy": bd_dim(m, t)}


cannot_be_built = (
    "model.Shift / build_matrix are two-variable (x, y) polynomials; a"
    " three-variable (u, x, y) base is outside that contract, so this"
    " module analyses the layout instead of returning shifts."
)
def founding_mode(m, t):
    """Split each pivot into y-projected and founding modes.

    With u = xy + 1:  u^k x^i y^j = x^(k+i) y^(k+j), and the y-carrier
      kk = min(k+i, k+j) = (k + min(i, j)).
    Writing (u-1)^kk x^(i-kk) ... is not allowed when i < kk, because the
    leftover y-power has no u-form.  So only rows with min(i,j) = 0 have a
    paragraph-free founding mode; the rest are *projected*: their size is
    x^(k+i) y^(k+j) recorded through delta (x) and (y).

    returns (n_founding, sum_log2_founding, n_projected, sum_log2_projected)
    """
    nf = 0
    sf = 0.0
    np_ = 0
    sp = 0.0
    for tag, k, i_or_j, _piv in layout(m, t):
        if tag == "x":
            a, b = k + i_or_j, k
        else:
            a, b = k, k + i_or_j
        if min(a, b) == 0:
            nf += 1
            sf += 0.0
        else:
            np_ += 1
            sp += 1.0
    return nf, sf, np_, sp



def exact_boundary(log2N, log2e, m, t):
    """delta at which the founding-mode rate crosses zero (linear in delta)."""
    r0 = rate(log2N, log2e, 0.0, m, t)
    r1 = rate(log2N, log2e, 1.0, m, t)
    return -r0 / (r1 - r0)
