"""Build integer lattices from a shift family, and estimate their determinant.

Two invariants guard this module (both were violated once, hence documented):
  1. the basis must be SQUARE -- rows > columns means the shift set is not a basis,
     and any determinant computed by zero-padding is meaningless (+inf margins);
  2. the determinant must never be computed by multiplying floats: entries span
     thousands of bits and the product underflows to -0.0 long before dim 25.
"""
import math
from dataclasses import dataclass

__all__ = [
    'BasisInfo', 'build_matrix', 'analyze_basis', 'log2_abs_det',
    'log2_covolume_gram', 'log2_lattice_det', 'log2_int', 'SuccessCondition',
]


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


@dataclass(frozen=True)
class BasisInfo:
    """Shape, exact rank and determinant convention of a row basis.

    A set of ``r`` independent rows in ``Z^k`` is a valid rank-``r`` lattice even
    when ``r < k``. Only rank deficiency is fatal. This distinction is kept in
    one place so model/backends/experiment cannot disagree about it again.
    """

    rows: int
    cols: int
    rank: int
    kind: str          # square_full | rect_full_row_rank | rank_deficient
    det_kind: str      # det | gram | none
    log2_det: float

    @property
    def usable(self) -> bool:
        """True when the rows define a full-row-rank lattice."""
        return self.kind != 'rank_deficient'

    @property
    def dim(self) -> int:
        """Lattice dimension: the number of independent rows."""
        return self.rank


def _matrix_shape(M):
    """Validate a rectangular integer matrix and return (rows, cols)."""
    n = len(M)
    if n == 0:
        return 0, 0
    cols = len(M[0])
    if any(len(row) != cols for row in M):
        raise ValueError('ragged matrix')
    return n, cols


def _rank_exact(M):
    """Exact rank, FLINT first and an integer elimination fallback second."""
    n, cols = _matrix_shape(M)
    if n == 0 or cols == 0:
        return 0
    try:
        from flint import fmpz_mat
        return int(fmpz_mat([[int(x) for x in row] for row in M]).rank())
    except ImportError:
        pass

    a = [[int(x) for x in row] for row in M]
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, n) if a[r][col]), None)
        if pivot is None:
            continue
        if pivot != rank:
            a[rank], a[pivot] = a[pivot], a[rank]
        prow = a[rank]
        pval = prow[col]
        for r in range(rank + 1, n):
            if not a[r][col]:
                continue
            val = a[r][col]
            # Integer row operation pval*row_r - val*row_p: clears this column
            # and preserves the row lattice up to a nonzero integer factor.
            a[r] = [pval * x - val * y for x, y in zip(a[r], prow)]
        rank += 1
        if rank == n:
            break
    return rank


def _gram_matrix(M):
    """Exact Gram matrix M M^T."""
    rows = [[int(x) for x in row] for row in M]
    return [[sum(a * b for a, b in zip(ri, rj)) for rj in rows] for ri in rows]


def _det_bareiss_square(M):
    """Exact integer determinant by fraction-free Bareiss elimination."""
    n = len(M)
    if n == 0:
        return 1
    a = [[int(x) for x in row] for row in M]
    prev = 1
    sign = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((r for r in range(k + 1, n) if a[r][k]), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * pivot - aik * a[k][j]) // prev
        prev = pivot
    return sign * a[n - 1][n - 1]


def log2_covolume_gram(M):
    """log2 sqrt(det(M M^T)) for a full-row-rank rectangular basis.

    The Gram determinant is the squared covolume of the row lattice. It is the
    determinant that enters the Howgrave-Graham/LLL bound when rows < columns.
    """
    n, cols = _matrix_shape(M)
    if n == 0:
        return float('-inf')
    if n > cols:
        raise ValueError(
            f'{n} rows cannot be independent in R^{cols}')
    gram = _gram_matrix(M)
    try:
        from flint import fmpz_mat
        det = int(fmpz_mat(gram).det())
    except ImportError:
        det = _det_bareiss_square(gram)
    if det <= 0:
        return float('-inf')
    return 0.5 * log2_int(det)


def analyze_basis(M):
    """Classify a row matrix and compute its exact log2 determinant/covolume.

    ``rect_full_row_rank`` is a valid lattice basis, not an error. Only
    ``rank_deficient`` is unusable. This is deliberately independent of the
    Shift/family layer.
    """
    n, cols = _matrix_shape(M)
    rank = _rank_exact(M)
    if n == 0 or rank == 0 or rank < n:
        return BasisInfo(n, cols, rank, 'rank_deficient', 'none', float('-inf'))
    if n == cols:
        return BasisInfo(n, cols, rank, 'square_full', 'det', log2_abs_det(M))
    return BasisInfo(
        n, cols, rank, 'rect_full_row_rank', 'gram', log2_covolume_gram(M))


def log2_lattice_det(M):
    """log2 determinant of the row lattice, dispatching square/rectangular."""
    return analyze_basis(M).log2_det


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