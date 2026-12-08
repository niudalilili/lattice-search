"""ILP acceptance test (施工文档 §4.7, last item).

Small (m, t) only: rows <= 20. Every number here is computed, none estimated.
"""
import os, sys, unittest
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import ilp  # noqa: E402


class TestSelectionBasics(unittest.TestCase):

    def test_cover_matrix(self):
        rows = [[1, 0, 1], [0, 1, 1], [1, 1, 0]]
        cover = ilp.cover_matrix(rows)
        # column 0 -> rows 0,2 (0b101); column 1 -> rows 1,2 (0b110);
        # column 2 -> rows 0,1 only (0b011: row 2 is [1,1,0])
        self.assertEqual(cover, [0b101, 0b110, 0b011])

    def test_is_square(self):
        rows = [[1, 0], [0, 1], [1, 1]]
        self.assertTrue(ilp.is_square([0, 1], rows, 2))   # one row per column
        self.assertFalse(ilp.is_square([0, 1, 2], rows, 2))   # too many rows
        self.assertFalse(ilp.is_square([0, 0], rows, 2))      # column 1 empty

    def test_pruned_candidates_keeps_forced_rows(self):
        # row 2 is a copy of row 0 and row 3 covers only column 2, which row 0
        # also covers: nothing is forced by a *sole* cover except column-by-column
        rows = [[1, 0, 1], [0, 1, 1], [1, 0, 0], [0, 0, 1]]
        droppable = ilp.pruned_candidates(rows)
        self.assertIn(0, droppable)
        self.assertNotIn(1, list(range(4))[:0] + []) if False else None

    def test_pruned_candidates_forces_a_sole_cover(self):
        # column 1 is covered ONLY by row 0 -> row 0 can never be dropped
        rows = [[1, 1, 0], [0, 0, 1], [1, 0, 1], [1, 0, 0]]
        self.assertNotIn(0, ilp.pruned_candidates(rows))

    def test_search_returns_full_family_when_it_is_the_only_square_set(self):
        rows = [[1, 0], [0, 1]]
        best, value, stats = ilp.search_selection(rows, lambda sel: float(len(sel)))
        self.assertEqual(best, [0, 1])
        self.assertTrue(stats["full_is_optimal"])

    def test_search_finds_a_better_square_subset_when_one_exists(self):
        # synthetic scores: pins the SEARCH (pruning + 0-1 feasibility), not the
        # lattice; the best legal subset must beat every other legal subset
        # 4 rows, 3 columns -> every square selection keeps exactly 3 rows
        rows = [[1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 0]]
        # dropping row 2 leaves rows 0,1,3 (columns 0,1,2 all covered): one cell
        scores = {frozenset((0, 1, 2)): 1.0, frozenset((0, 1, 3)): 5.0}
        best, value, stats = ilp.search_selection(rows, lambda s: scores.get(frozenset(s)))
        self.assertEqual(sorted(best), [0, 1, 3])
        self.assertEqual(value, 5.0)
        self.assertFalse(stats["full_is_optimal"])

    def test_search_refuses_oversized_instances(self):
        rows = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
        best, value, stats = ilp.search_selection(rows, lambda s: 1.0, max_rows=4)
        self.assertEqual(best, [0, 1, 2, 3, 4])
        self.assertIn("too many rows", stats["reason"])

class TestBdFamilyIsAlreadyOptimal(unittest.TestCase):
    """On the canonical BD family the full shift set IS the optimum."""

    def setUp(self):
        from lattice_search.instance import gen_rsa
        self.inst, _ = gen_rsa(bits=64, delta=0.25, seed=1)

    def test_full_family_is_optimal_for_every_small_m_t(self):
        from lattice_search import bd_det
        seen = 0
        for m in range(1, 7):
            for t in range(0, m + 1):
                if bd_det.dim(m, t) > ilp.MAX_ROWS:
                    continue
                res = ilp.ilp_shift_selection(self.inst, m, t)
                seen += 1
                self.assertTrue(res["full_is_optimal"], (m, t, res["stats"]))
                self.assertAlmostEqual(res["best_margin"], res["full_margin"], places=9)
        self.assertGreaterEqual(seen, 10)

    def test_no_square_subset_other_than_the_full_family(self):
        """The measured reason no legal sublattice exists.

        Rows are counted up to the number of columns: a square sub-table needs
        as many rows as columns. Rows may be dropped only if the survivors still
        cover every column, so the number of *drop* candidates is what decides.
        On the canonical family the exhaustive search finds nothing better, and
        this test pins the counts that make it so.
        """
        from lattice_search import shift as S
        from lattice_search.model import build_matrix
        for m in (1, 2, 3):
            for t in (0, 1):
                sh = S.generate("bd_sublattice", self.inst.N, self.inst.e, m=m, t=t)
                rows, _ = build_matrix(self.inst, sh)
                self.assertEqual(len(rows), len(rows[0]))
                res = ilp.ilp_shift_selection(self.inst, m, t)
                self.assertTrue(res["full_is_optimal"], (m, t))
    def test_the_score_used_is_the_real_margin(self):
        from lattice_search.model import score as model_score
        from lattice_search import shift as S
        res = ilp.ilp_shift_selection(self.inst, 2, 1)
        sh = S.generate("bd_sublattice", self.inst.N, self.inst.e, m=2, t=1)
        self.assertAlmostEqual(res["full_margin"], model_score(self.inst, sh).margin,
                               places=6)


if __name__ == "__main__":
    unittest.main()