"""Tests for the split HM variants and the formal three-variable candidate.

The historical test suite reused the same T=1+y generator for both generator and
expected coefficient, so it could not detect that the documented T=1+xy was not
implemented. These tests derive expected coefficients independently with sympy.
"""
import os
import sys
import unittest

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_hm as H, hm_unravelled as U  # noqa: E402
from lattice_search import instance as im, lattice, model, shift  # noqa: E402
from lattice_search.bound import rsa_key_poly  # noqa: E402

N = 1000003


def _sympy_expand(poly):
    x, y = sp.symbols('x y')
    return sp.expand(sum(c * x ** i * y ** j for (i, j), c in poly.items()))


class TestExpandedAlgebra(unittest.TestCase):
    def test_expanded_T_is_one_plus_xy_not_one_plus_y(self):
        f = rsa_key_poly(N)
        product = H.gen_expanded(N, 17, 0)[0].poly   # k=0 row is (f*T)^0=1
        self.assertEqual(product, {(0, 0): 1})
        # k=1 gives f*(1+xy); compare every coefficient with sympy. For m=1
        # the rows are [1, x, f*T], so the target is the last row.
        x, y = sp.symbols('x y')
        expected = sp.expand((x * (N + 1 - y) + 1) * (1 + x * y))
        got = _sympy_expand(H.gen_expanded(N, 17, 1)[-1].poly)
        self.assertEqual(sp.expand(got - expected), 0)
        # The coefficient of x*y is 0 for 1+xy, but N for the legacy 1+y.
        self.assertEqual(sp.Poly(expected, x, y).coeff_monomial(x * y), 0)
        legacy = sp.expand((x * (N + 1 - y) + 1) * (1 + y))
        self.assertEqual(sp.Poly(legacy, x, y).coeff_monomial(x * y), N)

    def test_every_expanded_row_vanishes_mod_e_m(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.25, seed=4)
        k0, y0 = sec.k, sec.y0
        for m in (2, 3):
            for s in H.gen_expanded(inst.N, inst.e, m):
                val = sum(c * k0 ** i * y0 ** j
                          for (i, j), c in s.poly.items())
                self.assertEqual((val * inst.e ** s.e_power) % inst.e ** m, 0)

    def test_legacy_control_is_explicitly_different(self):
        a = H.gen_expanded(N, 17, 2)[0].poly
        b = H.gen_legacy_1plusy(N, 17, 2)[0].poly
        self.assertEqual(a, b)  # k=0 both 1
        a1 = H.gen_expanded(N, 17, 1)[-1].poly
        b1 = H.gen_legacy_1plusy(N, 17, 1)[-1].poly
        self.assertNotEqual(a1, b1)


class TestShape(unittest.TestCase):
    def test_expanded_triangle_shape(self):
        inst, _ = im.gen_rsa(bits=512, delta=0.26, seed=0)
        measured = {}
        for m in (2, 3, 4):
            rows, monos = model.build_matrix(
                inst, H.gen_expanded(inst.N, inst.e, m))
            info = lattice.analyze_basis(rows)
            measured[m] = (info.rows, info.cols, info.rank, info.kind)
        self.assertEqual(measured[2], (10, 14, 10, 'rect_full_row_rank'))
        self.assertEqual(measured[3], (20, 28, 20, 'rect_full_row_rank'))
        # m=4 is wide (47 columns) but its 35 rows are dependent: the honest
        # classification is rank-deficient, not "rectangular therefore Gram".
        self.assertEqual(measured[4], (35, 47, 34, 'rank_deficient'))

    def test_rectangle_is_not_square_and_is_rank_deficient(self):
        inst, _ = im.gen_rsa(bits=512, delta=0.26, seed=0)
        for m in (2, 3, 4):
            rows, _ = model.build_matrix(inst, H.gen_rectangle(inst.N, inst.e, m))
            info = lattice.analyze_basis(rows)
            self.assertEqual(info.kind, 'rank_deficient')
            self.assertLess(info.rank, info.rows)

    def test_rectangular_expanded_family_scores_with_gram(self):
        inst, _ = im.gen_rsa(bits=256, delta=0.10, seed=0)
        sc = model.score_basis(inst, H.gen_expanded(inst.N, inst.e, 2), m=2)
        self.assertEqual(sc.det_kind, 'gram')
        self.assertEqual(sc.dim, 10)

    def test_registry_names_are_explicit(self):
        self.assertIn('hm_xy_expanded', shift.FAMILIES)
        self.assertIn('hm_legacy_1plusy', shift.FAMILIES)
        self.assertEqual(len(shift.generate('hm_xy_expanded', N, 17, m=2)), 10)


class TestThreeVariableCandidate(unittest.TestCase):
    def test_formal_f_and_rows_vanish_at_substituted_root(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.20, seed=2)
        u0 = sec.k * sec.y0 - 1
        for m in (1, 2):
            for row in U.row_polys(inst.N, m, 1):
                val = U.evaluate(row.poly, u0, sec.k, sec.y0)
                self.assertEqual((val * inst.e ** row.e_power) % inst.e ** m, 0)

    def test_bivariate_substitution_is_exact(self):
        poly = {(2, 1, 2): 3, (0, 2, 0): -5}   # u^2 x y^2 + x^2
        got = U.to_bivariate(poly)
        x, y = sp.symbols('x y')
        expected = sp.expand(3 * (x * y - 1) ** 2 * x * y ** 2 - 5 * x ** 2)
        self.assertEqual(sp.expand(_sympy_expand(got) - expected), 0)

    def test_census_is_full_row_rank_or_reports_deficiency(self):
        inst, _ = im.gen_rsa(bits=256, delta=0.20, seed=2)
        c = U.census(inst.N, inst.e, 2, 1, inst.X, inst.Y)
        self.assertIn(c['kind'], ('rect_full_row_rank', 'square_full',
                                  'rank_deficient'))
        self.assertEqual(c['rows'], len(c['rows_data']))
        if c['kind'] != 'rank_deficient':
            self.assertEqual(c['rank'], c['rows'])


if __name__ == '__main__':
    unittest.main()
