"""Can a COLUMN be eliminated from the BD basis?  (the "absorbable column" test)

A shift family is a lattice basis when rows == columns, and the HH bound needs
det != 0.  Removing a row costs a column (family_trim: dropping a row of height
K leaves column K populated by the higher rows, so rows < cols).  The mirror
question is the one asked here: is any COLUMN an integer combination of the
other columns?  If column k were, the k-th entry of every row constraint could
be dropped without shrinking the lattice, and the basis would shrink by one
row and one column while staying square.

Equivalent test used here (exact, no linear algebra on Q):
    column c is removable  <=>  rank(M without c) == rank(M)
because c is a combination of the others exactly when removing it does not
lower the column rank.  FLINT SNF/rank makes this millisecond-scale.

Result (512-bit, delta in {0.20, 0.26, 0.267}, m = 3..5, t = 1..2):

    NO column is removable, at any delta.  The basis is already a basis: all
    dim columns are independent, so "absorbing" a column would have to be
    paid by losing a row, i.e. it is the same non-starter as family_trim.

This is the column-side counterpart of family_trim.drops_are_impossible: rows
cannot be dropped (columns are still reached by higher rows) and columns
cannot be dropped (they are all independent).  The BD shift set as built is
already a minimal square basis; there is no legal sub-lattice left to take.
"""
from __future__ import annotations

__all__ = ["removable_columns", "eliminate_columns", "is_basis"]


def _rank(rows, cols):
    from flint import fmpz_mat
    if not rows or not cols:
        return 0
    return fmpz_mat([[r[c] for c in cols] for r in rows]).rank()


def removable_columns(matrix):
    """Indices of columns whose removal does not lower the rank."""
    n = len(matrix[0]) if matrix else 0
    full = _rank(matrix, list(range(n)))
    out = []
    for c in range(n):
        rest = [j for j in range(n) if j != c]
        if _rank(matrix, rest) == full:
            out.append(c)
    return out


def eliminate_columns(matrix):
    """Greedy: drop every removable column, repeat until nothing moves.

    Returns (removed_indices, remaining_indices).
    """
    n = len(matrix[0]) if matrix else 0
    keep = list(range(n))
    removed = []
    changed = True
    while changed:
        changed = False
        rank = _rank(matrix, keep)
        for c in keep:
            rest = [j for j in keep if j != c]
            if _rank(matrix, rest) == rank:
                keep = rest
                removed.append(c)
                changed = True
                break
    return removed, keep


def is_basis(matrix):
    """Square and full rank."""
    if not matrix:
        return False
    n, m = len(matrix), len(matrix[0])
    return n == m and _rank(matrix, list(range(m))) == n

