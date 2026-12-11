"""Contract tests for square and rectangular lattice bases.

The repository previously treated ``rows != columns`` as "not a lattice basis".
That is false: r independent rows in Z^k define a rank-r lattice whose
determinant is the Gram covolume sqrt(det(M M^T)). These tests pin the corrected
classification so model, lattice, experiment and backends stay consistent.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import backends, lattice, model  # noqa: E402


class TestAnalyzeBasis(unittest.TestCase):
    def test_square_full_rank(self):
        info = lattice.analyze_basis([[2, 0, 0], [0, 3, 0], [0, 0, 5]])
        self.assertEqual(info.kind, 'square_full')
        self.assertEqual(info.det_kind, 'det')
        self.assertEqual(info.rank, 3)
        self.assertAlmostEqual(info.log2_det, math.log2(30), places=9)

    def test_rectangular_full_row_rank_uses_gram(self):
        info = lattice.analyze_basis([[2, 0, 0], [0, 3, 0]])
        self.assertEqual(info.kind, 'rect_full_row_rank')
        self.assertEqual(info.det_kind, 'gram')
        self.assertEqual((info.rows, info.cols, info.rank), (2, 3, 2))
        self.assertAlmostEqual(info.log2_det, math.log2(6), places=9)
        self.assertTrue(info.usable)

    def test_rectangular_dependent_rows_are_not_a_gram_basis(self):
        info = lattice.analyze_basis([[1, 2, 3], [2, 4, 6]])
        self.assertEqual(info.kind, 'rank_deficient')
        self.assertEqual(info.rank, 1)
        self.assertFalse(info.usable)
        self.assertEqual(info.log2_det, float('-inf'))

    def test_rows_more_than_columns_is_rank_deficient(self):
        info = lattice.analyze_basis([[1, 0], [0, 1], [2, 3]])
        self.assertEqual(info.kind, 'rank_deficient')

    def test_ragged_rejected(self):
        with self.assertRaises(ValueError):
            lattice.analyze_basis([[1, 2], [3]])

    def test_gram_covolume_matches_hand_computation(self):
        # rows (1,1,0),(1,0,1); Gram=[[2,1],[1,2]], det=3
        got = lattice.log2_covolume_gram([[1, 1, 0], [1, 0, 1]])
        self.assertAlmostEqual(got, 0.5 * math.log2(3), places=9)


class TestModelScore(unittest.TestCase):
    def setUp(self):
        self.inst = model.Instance(N=143, e=17, delta=0.25, X=2, Y=3)

    def test_rectangular_shift_table_scores(self):
        shifts = [
            model.Shift({(0, 0): 1, (1, 0): 1}),
            model.Shift({(0, 0): 1, (0, 1): 1}),
        ]
        sc = model.score(self.inst, shifts, m=1)
        self.assertEqual((sc.rows, sc.cols, sc.rank), (2, 3, 2))
        self.assertEqual(sc.det_kind, 'gram')
        self.assertEqual(sc.dim, 2)

    def test_dependent_shift_table_rejected(self):
        shifts = [
            model.Shift({(0, 0): 1, (1, 0): 1}),
            model.Shift({(0, 0): 2, (1, 0): 2}),
        ]
        with self.assertRaises(model.RankDeficientBasisError):
            model.score(self.inst, shifts, m=1)


class TestBackendsRectangular(unittest.TestCase):
    def test_reduce_rectangular_basis_preserves_covolume(self):
        M = [[2, 0, 0], [0, 3, 0]]
        before = lattice.analyze_basis(M).log2_det
        R = backends.reduce_basis(M)
        after = lattice.analyze_basis(R).log2_det
        self.assertEqual(len(R), 2)
        self.assertTrue(all(len(row) == 3 for row in R))
        self.assertAlmostEqual(before, after, places=9)

    def test_reduce_rows_more_than_columns_rejected(self):
        with self.assertRaises(ValueError):
            backends.reduce_basis([[1, 0], [0, 1], [1, 1]])


class TestExperimentDetTag(unittest.TestCase):
    def test_det_tag_uses_rank_not_only_shape(self):
        from lattice_search import experiment
        self.assertEqual(experiment.det_tag([[2, 0, 0], [0, 3, 0]],
                                            [(0, 0), (1, 0), (0, 1)]), 'gram')
        self.assertEqual(experiment.det_tag([[1, 2, 3], [2, 4, 6]],
                                            [(0, 0), (1, 0), (0, 1)]),
                         'rank-deficient')


if __name__ == '__main__':
    unittest.main()
