"""Selection tests: legacy square search and corrected rank-aware search."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import ilp  # noqa: E402


class TestSelectionBasics(unittest.TestCase):
    def test_cover_matrix(self):
        rows = [[1, 0, 1], [0, 1, 1], [1, 1, 0]]
        self.assertEqual(ilp.cover_matrix(rows), [0b101, 0b110, 0b011])

    def test_is_square(self):
        rows = [[1, 0], [0, 1], [1, 1]]
        self.assertTrue(ilp.is_square([0, 1], rows, 2))
        self.assertFalse(ilp.is_square([0, 1, 2], rows, 2))
        self.assertFalse(ilp.is_square([0, 0], rows, 2))

    def test_legacy_square_search_finds_subset(self):
        # 4 rows, 3 columns: a square selection keeps exactly 3 independent rows
        rows = [[1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 0]]
        scores = {frozenset((0, 1, 2)): 1.0, frozenset((0, 1, 3)): 5.0}
        best, value, stats = ilp.search_selection(
            rows, lambda s: scores.get(frozenset(s)))
        self.assertEqual(sorted(best), [0, 1, 3])
        self.assertEqual(value, 5.0)
        self.assertFalse(stats["full_is_optimal"])

    def test_rank_search_accepts_rectangular_subset(self):
        rows = [[1, 0, 0], [0, 1, 0], [1, 1, 0]]
        # all three rows are dependent; any two of the first two are a valid
        # rank-2 basis in R^3 and score better than the unusable full set.
        def score(sel):
            if len(sel) != 2:
                return None
            return 10.0 if set(sel) == {0, 1} else 1.0

        best, value, stats = ilp.search_rank_selection(
            rows, score, target_rank=2)
        self.assertEqual(sorted(best), [0, 1])
        self.assertEqual(value, 10.0)
        self.assertTrue(stats["complete"])

    def test_rank_search_reports_cap(self):
        rows = [[1 if i == j else 0 for j in range(8)] for i in range(8)]
        best, value, stats = ilp.search_rank_selection(
            rows, lambda s: float(len(s)), max_evaluations=5, target_rank=2)
        self.assertFalse(stats["complete"])
        self.assertIn("cap", stats["reason"])

    def test_oversized_is_not_a_proof(self):
        rows = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
        best, value, stats = ilp.search_rank_selection(
            rows, lambda s: 1.0, max_rows=4)
        self.assertFalse(stats["complete"])
        self.assertIn("too many rows", stats["reason"])


class TestBdRankSelection(unittest.TestCase):
    def setUp(self):
        from lattice_search.instance import gen_rsa
        self.inst, _ = gen_rsa(bits=64, delta=0.25, seed=1)

    def test_ilp_reports_shape_and_completeness(self):
        # dim=9 -> 511 subsets, genuinely exhaustive.
        res = ilp.ilp_shift_selection(self.inst, 2, 1, target_rank=2)
        self.assertIn(res["full_kind"], ('square_full', 'rect_full_row_rank'))
        self.assertIn(res["best_kind"], ('square_full', 'rect_full_row_rank'))
        self.assertTrue(res["stats"]["complete"])
        self.assertEqual(res["selection"], sorted(set(res["selection"])))

    def test_large_cell_is_reported_incomplete_not_proved(self):
        res = ilp.ilp_shift_selection(
            self.inst, 4, 1, max_evaluations=50, target_rank=2)
        self.assertFalse(res["stats"]["complete"])
        self.assertIn('cap', res["stats"]["reason"])

    def test_full_margin_matches_model_score(self):
        from lattice_search.model import score as model_score
        from lattice_search import shift as S
        res = ilp.ilp_shift_selection(self.inst, 2, 1)
        sh = S.generate('bd_sublattice', self.inst.N, self.inst.e, m=2, t=1)
        self.assertAlmostEqual(res["full_margin"], model_score(self.inst, sh).margin,
                               places=6)


if __name__ == '__main__':
    unittest.main()
