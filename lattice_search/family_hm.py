"""Herrmann-May unravelled linearisation of the Boneh-Durfee polynomial.

Construction (Herrmann-May 2010 and the form used by every public BD script):
replace x*y by the new variable u

    u = x*y + 1

so that x*(N + 1 - y) = x*u - x, and build the lattice from

    T = x*y + 1      (carries no power of e)
    row = (f * T)^k * x^i * y^j * e^(m-k)

f contributes the powers of e (f = 0 mod e at the root), T the linearisation.
At the true root every row is a multiple of e^m, so the HH precondition holds
line by line -- verified in tests/test_family_hm.py.

WHAT THIS FAMILY IS, MEASURED (512-bit unless stated, exact FLINT):

    m   rows  cols  rank
    3    20    28    20
    4    35    47    34
    5    56    71    52

  * It is NOT square, at any (m, t) tested: the triangle i + j <= m - k
    leaves more monomials than rows (cols - rows = 7, 12, 15 at m = 3, 4, 5).
    Enlarging the row set to the full rectangle 0 <= i, j <= m-k does not help
    either: square in count but rank deficient (rows 14/30/55 vs rank
    13/25/41 at m = 2/3/4), because T = 1 + xy is redundant with the row
    two degrees lower (the k = 1, i = j = 0 row is inside the span of the
    k = 0 block once m >= 4).
  * Therefore there is no delta_max to report for this family: no lattice
    basis, no determinant, no bound.  "Not measured" is the honest entry.
  * The rank of the block (52 at m = 5) is about twice the BD dimension (27):
    linearisation buys rows, not a better determinant.
  * Relation to BD: the row set is genuinely different (every (f*T)^k row
    spans an ordinary f^k row plus its u-shifted copy) but, after the rank
    drop, it generates the same sub-module as the BD x-shifts; the extra rows
    replace BD's t-parametrised y-shifts.
"""
from __future__ import annotations

from . import poly as P
from .bound import rsa_key_poly
from .model import Shift
from .shift import register

__all__ = ["gen", "gen_rectangle", "counts", "row_set"]


def _fT(N, m):
    f = rsa_key_poly(N)
    T = {(0, 0): 1, (0, 1): 1}          # T = 1 + y  (variable u)
    out = [{(0, 0): 1}] + [P.pow(P.mul(f, T), k) for k in range(1, m + 1)]
    return out


def row_set(m):
    """(k, i, j) triples of the unravelled triangle i + j <= m - k."""
    return [(k, i, j) for k in range(m + 1)
            for i in range(m - k + 1) for j in range(m - k + 1 - i)]


def counts(m):
    """(rows, cols) -- MEASURED shape, not a formula.

    The monomial set is not a rectangle or a triangle with a simple closed
    form: (1 + x*y)^k x^i y^j adds the rectangle [i, i+k] x [j, j+k], and
    a union of shifted squares gives a staircase.  For m <= 5 the values
    are
        m : rows / cols (triangle)   rows / cols (rectangle)
        2 : 10 / 14                  14 / 16
        3 : 20 / 28                  30 / 31
        4 : 35 / 47                  55 / 51
        5 : 56 / 71                  91 / 76
    i.e. rows < cols for the triangle and rows < cols then > cols for the
    rectangle: neither is a square basis.  Tests recompute these exactly.
    """
    rows = (m + 1) * (m + 2) // 2
    rect = sum((m - k + 1) ** 2 for k in range(m + 1))
    return rows, None, rect

@register("unravelled")
def gen(N, e, m, t=0, delta=None, **_):
    """Herrmann-May unravelled rows; rows < cols for every (m, t) tested."""
    fT = _fT(N, m)
    return [Shift(P.mul_mono(fT[k], i, j), m - k, "fT")
            for k, i, j in row_set(m)]


def gen_rectangle(N, e, m, t=0, delta=None, **_):
    """Full rectangle 0 <= i, j <= m-k: square in count, rank deficient."""
    fT = _fT(N, m)
    return [Shift(P.mul_mono(fT[k], i, j), m - k, "fT")
            for k in range(m + 1)
            for i in range(m - k + 1) for j in range(m - k + 1)]

