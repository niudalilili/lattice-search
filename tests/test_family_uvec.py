"""Tests for lattice_search.family_uvec -- the (u,x,y) basis NEGATIVE result.

The claim under test is structural, not statistical: with the k-threshold, the
(u,x,y) basis is square and triangular for t = 0, and provably NOT square for
every t >= 1, because the y-rows spill into the mixed u^c x^a y^j family.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import instance as im  # noqa: E402
from lattice_search import family_uvec as F  # noqa: E402


class TestSubstitution(unittest.TestCase):
    def test_u_equals_xy_minus_one(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.2, seed=1)
        k, y0 = sec.k, sec.p + sec.q
        u0 = k * y0 - 1
        self.assertEqual((k * (inst.N + 1) - u0) % inst.e, 0)
        self.assertEqual(k * (inst.N + 1) - u0, inst.e * sec.d)

    def test_fk_expansion_pivot_is_u_to_the_k(self):
        d = F.fk_ux(101, 3)
        # f^3 has terms u^c x^(3-c); max c is exactly 3
        self.assertEqual(max(c for c, _a, _b in d), 3)
        self.assertIn((3, 0, 0), d)
        for c, a, _b in d:
            self.assertEqual(a, 3 - c)

    def test_u_bound_is_x_times_y(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.2, seed=1)
        U = F.u_bound(inst.X, inst.Y)
        self.assertLess(abs(sec.k * (sec.p + sec.q) - 1), U)


class TestTriangularityWithoutYShifts(unittest.TestCase):
    """t = 0: the x-block alone IS a clean triangular basis."""

    def test_t0_is_square_and_triangular(self):
        for m in (1, 2, 3, 4, 5):
            polys, cols, pivots, spec = F.build(101, m, 0)
            self.assertEqual(len(polys), len(cols), msg="m=%d not square" % m)
            self.assertEqual(len(set(pivots)), len(polys),
                             msg="m=%d pivots not distinct" % m)
            for poly in polys:
                self.assertTrue(set(poly) <= set(cols))

    def test_t0_pivots_are_the_u_power(self):
        polys, cols, pivots, spec = F.build(101, 3, 0)
        for poly, piv in zip(polys, pivots):
            self.assertEqual(piv, max(poly))


class TestNonSquareWithYShifts(unittest.TestCase):
    """t >= 1: the y-rows leave the declared column set -- by construction."""

    def test_build_raises_for_t_ge_1(self):
        for m, t in ((3, 1), (4, 1), (4, 2), (5, 2)):
            with self.assertRaises(F.NonTriangularError,
                                   msg="m=%d t=%d must be rejected" % (m, t)):
                F.build(101, m, t)

    def test_non_strict_mode_shows_out_of_range_support(self):
        """Without strict, build still returns data -- with support escaping the columns.

        The nominal column count {u^k x^i} U {u^k y^j} happens to equal the row
        count, but the y-rows reach mixed columns outside it, which is the
        actual defect (and why a strict build refuses).
        """
        polys, cols, pivots, spec = F.build(101, 4, 1, strict=False)
        colset = set(cols)
        escaping = [p for p in polys if set(p) - colset]
        self.assertTrue(escaping, msg="expected rows with support outside columns")

    def test_y_row_generates_mixed_columns(self):
        """y^j f^k produces u^c x^a y^j with a > 0 -- the mixed family."""
        polys = F.row_polys(101, 3, 1)
        spec = F._rows_spec(3, 1)
        y_rows = [p for p, s in zip(polys, spec) if s[0] == "y"]
        self.assertTrue(y_rows)
        y_row = y_rows[-1]                      # k = 2 or 3
        mixed = [term for term in y_row if term[2] > 0 and term[1] > 0]
        self.assertTrue(mixed, msg="expected mixed u^c x^a y^j terms")

    def test_union_of_support_exceeds_rows(self):
        """Even taking every reachable column, columns > rows."""
        for m, t in ((3, 1), (4, 1), (4, 2)):
            rows, piv, union = F.column_census(101, m, t)
            self.assertEqual(rows, piv, msg="pivots should still be distinct")
            self.assertGreater(union, rows,
                               msg="m=%d t=%d union must exceed rows" % (m, t))

    def test_no_zero_padding(self):
        """A rejected build must not hand back a padded square matrix."""
        try:
            polys, cols, pivots, spec = F.build(101, 3, 1)
        except F.NonTriangularError:
            return                              # expected
        self.assertEqual(len(polys), len(cols))
        for poly in polys:
            self.assertTrue(set(poly) <= set(cols))


class TestStatusDocumented(unittest.TestCase):
    def test_module_states_the_open_rectangular_status(self):
        self.assertIn("OPEN / HISTORICAL", F.__doc__)
        self.assertIn("Gram determinant", F.__doc__)
        self.assertIn("fixed-target-rank", F.__doc__)


if __name__ == "__main__":
    unittest.main()