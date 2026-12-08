"""Tests for lattice_search.col_absorb -- is any BD column absorbable?

    python -m unittest tests.test_col_absorb

Answer: no.  All dim columns of the (square) BD basis are independent at
every delta, so no column can be absorbed without losing a row; the
sub-lattice road is closed from both sides (family_trim closed the rows).
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import col_absorb as C                        # noqa: E402
from lattice_search import family_bd as FB                        # noqa: E402
from lattice_search.model import build_matrix                      # noqa: E402


def basis(delta=0.26, bits=512, m=4, t=1, seed=0):
    from lattice_search.instance import gen_rsa
    inst, sec = gen_rsa(bits=bits, delta=delta, seed=seed)
    rows, monos = build_matrix(inst, FB.gen_bd(inst.N, inst.e, m, t))
    return rows, monos, inst, sec


class TestRemovableColumns(unittest.TestCase):
    def test_no_column_is_removable(self):
        # 512-bit, three deltas, five (m, t) shapes -- all independent
        for delta in (0.20, 0.26, 0.267):
            for m, t in ((3, 1), (4, 1), (4, 2), (5, 1)):
                rows, monos, _i, _s = basis(delta, m=m, t=t)
                self.assertEqual(len(rows), len(monos), msg=f"m={m} t={t}")
                self.assertEqual(C.removable_columns(rows), [],
                                 msg=f"delta={delta} m={m} t={t}")

    def test_greedy_elimination_removes_nothing(self):
        rows, monos, _i, _s = basis(0.26, m=4, t=1)
        removed, keep = C.eliminate_columns(rows)
        self.assertEqual(removed, [])
        self.assertEqual(len(keep), len(monos))

    def test_the_basis_is_already_minimal(self):
        # square + full rank at the boundary too: nothing left to take
        for delta in (0.26, 0.267):
            rows, monos, _i, _s = basis(delta, m=4, t=1)
            self.assertTrue(C.is_basis(rows), msg=f"delta={delta}")


class TestTheTool(TestRemovableColumns):
    """Sanity: the detector does find removable columns when they exist."""

    def test_duplicate_column_is_removable(self):
        self.assertEqual(C.removable_columns([[1, 1], [0, 0]]), [0, 1])

    def test_redundant_dependent_column_is_removable(self):
        # two of the three columns are identical, so ANY single-column
        # drop keeps the rank -- the detector reports all of them
        M = [[1, 0, 1], [0, 1, 1], [1, 0, 1]]
        self.assertEqual(C.removable_columns(M), [0, 1, 2])

    def test_one_spare_column_among_independent_ones(self):
        # 3 rows x 4 columns, rank 3: exactly one column is redundant
        M = [[1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]]
        rem = C.removable_columns(M)
        self.assertIn(3, rem)
        self.assertEqual(C._rank(M, [0, 1, 2]), 3)
    def test_independent_columns_are_not(self):
        self.assertEqual(C.removable_columns([[1, 0], [0, 1]]), [])

    def test_is_basis_flags_rectangular_and_singular(self):
        self.assertTrue(C.is_basis([[1, 0], [0, 2]]))
        self.assertFalse(C.is_basis([[1, 2], [2, 4]]))
        self.assertFalse(C.is_basis([[1, 0, 0]]))


if __name__ == "__main__":
    unittest.main(verbosity=2)

