"""Build integer lattices from a shift family, and estimate their determinant.

Two invariants guard this module (both were violated once, hence documented):
  1. the basis must be SQUARE -- rows > columns means the shift set is not a basis,
     and any determinant computed by zero-padding is meaningless (+inf margins);
  2. the determinant must never be computed by multiplying floats: entries span
     thousands of bits and the product underflows to -0.0 long before dim 25.
"""
import math

__all__ = ['build_matrix', 'log2_abs_det', 'log2_int', 'SuccessCondition']


def build_matrix(shifts, X, Y):
    """shifts: list of sparse polys. Rows are scaled by X^i * Y^j so that a root
    (x0, y0) with |x0| < X, |y0| < Y maps to a small integer vector."""
    monos = sorted({m for p in shifts for m in p})
    idx = {m: c for c, m in enumerate(monos)}
    M = []
    for p in shifts:
        row = [0] * len(monos)
        for (i, j), c in p.items():
            row[idx[(i, j)]] = c * (X ** i) * (Y ** j)
        M.append(row)
    return M, monos


def log2_int(x):
    """log2|x| for arbitrarily large integers (never overflows to float)."""
    x = abs(int(x))
    if x == 0:
        return float('-inf')
    b = x.bit_length()
    if b <= 900:
        return math.log2(x)
    shift = b - 64
    return shift + math.log2(x >> shift)


def log2_abs_det(M):
    """log2 |det(M)| for a SQUARE integer matrix.

    Raises ValueError for non-square input: a rectangular shift table is not a
    lattice basis, and silently padding it produces +inf margins that look like
    a successful attack. Use flint's exact determinant when available.
    """
    n = len(M)
    if n == 0:
        return float('-inf')
    cols = len(M[0])
    if any(len(r) != cols for r in M):
        raise ValueError('ragged matrix')
    if n != cols:
        raise ValueError(
            f'matrix is {n}x{cols}: a shift family must be square (rows == monomials) '
            'to define a lattice determinant; this family is not a basis')
    try:
        from flint import fmpz_mat
        d = int(fmpz_mat([[int(x) for x in r] for r in M]).det())
        return log2_int(d)
    except ImportError:
        return _log2_abs_det_float(M)


def _log2_abs_det_float(M):
    """Fallback: row-normalised LU with per-pivot log accumulation.

    Accumulating logs of pivots (instead of multiplying them) is what keeps this
    from collapsing to -0.0; precision is float64, so treat it as ~1e-12 relative.
    """
    n = len(M)
    rows, shift = [], 0.0
    for row in M:
        mx = max(abs(int(x)) for x in row)
        if mx == 0:
            return float('-inf')
        rows.append([int(x) / mx for x in row])
        shift += math.log2(mx)
    total = 0.0
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(rows[r][i]))
        piv = rows[p][i]
        if abs(piv) < 1e-12:
            return float('-inf')
        if p != i:
            rows[i], rows[p] = rows[p], rows[i]
        total += math.log2(abs(piv))
        for r in range(i + 1, n):
            f = rows[r][i] / piv
            if f:
                for c in range(i, n):
                    rows[r][c] -= f * rows[i][c]
    return shift + total


class SuccessCondition:
    """Howgrave-Graham / LLL success test in log2 space.

    LLL guarantees ||b1|| <= 2^((dim-1)/4) * det^(1/dim).
    A vector this short yields a polynomial vanishing over Z if its norm is
    below the modulus bound e^m / sqrt(dim). So we need:

        log2(det)/dim + (dim-1)/4  <  m*log2(e) - 0.5*log2(dim)
    """

    def __init__(self, dim, log2_det, log2_modulus, m):
        self.dim = dim
        self.log2_det = log2_det
        self.log2_modulus = log2_modulus
        self.m = m

    @property
    def lhs(self):
        return self.log2_det / self.dim + (self.dim - 1) / 4.0

    @property
    def rhs(self):
        return self.m * self.log2_modulus - 0.5 * math.log2(self.dim)

    @property
    def margin(self):
        return self.rhs - self.lhs

    @property
    def ok(self):
        return self.margin > 0

    def __repr__(self):
        return (f'SuccessCondition(dim={self.dim}, margin={self.margin:.2f} bits, '
                f'ok={self.ok})')