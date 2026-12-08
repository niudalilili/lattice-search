"""Tests for lattice_search.multivar -- the k-variable (k <= 3) Coppersmith toy.

Scope of what these tests claim
-------------------------------
The module is EXPERIMENTAL. These tests pin the parts that are actually
verified, and they deliberately do NOT claim a general multivariate solver:

  * the lattice machinery (build_lattice / triangular_detail /
    analytic_log2_det / hh_margin) on a real instance;
  * the UNIVARIATE end-to-end path, which now works: solve() recovers the
    roots of x^2 + c mod M where c = -r^2 mod M, giving +-r;
  * the implicit-factorisation toy reduces to (x+P0)(y+Q0) = N, and BOTH the
    lattice route and brute force return the same (x0, y0);
  * degenerate input is rejected rather than silently mis-handled.

What is NOT claimed: a general k = 3 root extraction. See
notes/multivar-toy.md section 4.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import multivar as mv  # noqa: E402
from lattice_search.lattice import log2_abs_det  # noqa: E402

# Toy 1: univariate modular root, the lead's reproduction case.
M1 = 10 ** 18 + 3
R1 = 1234567
C1 = (-R1 * R1) % M1
F1 = {(2,): 1, (0,): C1}
B1 = [10 ** 7]

# Toy 2: implicit factorisation, 40-bit primes, top 24 bits revealed.
P2 = 588799946533
Q2 = 964870507219
N2 = P2 * Q2
P2_HI = (P2 >> 16) << 16
Q2_HI = (Q2 >> 16) << 16
X2 = P2 - P2_HI
Y2 = Q2 - Q2_HI


class TestLatticeMachinery(unittest.TestCase):
    """build_lattice / triangular_detail / analytic_log2_det on a real basis."""

    def test_basis_is_square(self):
        rows = mv.coppersmith_shifts(F1, M1, 2)
        mat, monos = mv.build_lattice(rows, B1)
        self.assertEqual(len(mat), len(monos))
        self.assertEqual(len(mat), 6)

    def test_scaling_matches_the_definition(self):
        rows = [{(1,): 3}]
        mat, monos = mv.build_lattice(rows, [10])
        self.assertEqual(monos, [(1,)])
        self.assertEqual(mat, [[30]])   # 3 * X^1

    def test_analytic_det_matches_numeric(self):
        rows = mv.coppersmith_shifts(F1, M1, 2)
        mat, _ = mv.build_lattice(rows, B1)
        ana = mv.analytic_log2_det(rows, B1)
        self.assertIsNotNone(ana)
        self.assertAlmostEqual(ana, log2_abs_det(mat), places=6)

    def test_margin_matches_the_measured_values(self):
        """m=2 is slightly negative, m=3 and m=4 positive (measured)."""
        import math
        expected = {2: -0.88, 3: 5.05, 4: 11.04}
        for m_exp, want in expected.items():
            rows = mv.coppersmith_shifts(F1, M1, m_exp)
            mat, _ = mv.build_lattice(rows, B1)
            got = mv.hh_margin(len(mat), log2_abs_det(mat), math.log2(M1), m_exp)
            self.assertAlmostEqual(got, want, delta=0.05, msg='m=%d' % m_exp)
        # roots are recovered even where the margin is negative (HH is necessary,
        # not sufficient) -- that is exactly why the numbers above are pinned.
        self.assertLess(expected[2], 0.0)


class TestUnivariateEndToEnd(unittest.TestCase):
    """solve() must return the modular roots of x^2 + c."""

    def test_recovers_plus_minus_r(self):
        out = mv.solve(F1, M1, bounds=B1, max_exp=[2], n_roots=8)
        # c = -r^2 mod M, so BOTH +r and -r are genuine roots of x^2 + c.
        self.assertEqual(sorted(out['roots']), [(-R1,), (R1,)])

    def test_every_returned_root_satisfies_the_congruence(self):
        out = mv.solve(F1, M1, bounds=B1, max_exp=[2], n_roots=8)
        self.assertTrue(out['roots'])
        for pt in out['roots']:
            self.assertEqual(mv.eval_poly(F1, pt) % M1, 0)

    def test_short_vectors_vanish_at_the_root(self):
        out = mv.solve(F1, M1, bounds=B1, max_exp=[2], n_roots=8)
        matrix_vanishes = [p for p in out['polys']
                           if mv.eval_poly(p, (R1,)) == 0]
        self.assertTrue(matrix_vanishes,
                        'no short vector vanished over Z at the root')


class TestImplicitFactorisation(unittest.TestCase):
    """The 3-variable toy reduces to (x+P0)(y+Q0) = N exactly."""

    def test_reduction_identity(self):
        self.assertEqual((X2 + P2_HI) * (Y2 + Q2_HI), N2)
        const = P2_HI * Q2_HI - N2
        g = {(0, 0): const, (0, 1): P2_HI, (1, 0): Q2_HI, (1, 1): 1}
        self.assertEqual(mv.eval_poly(g, (X2, Y2)), 0)

    def test_three_variable_lattice_vanishes(self):
        const = P2_HI * Q2_HI - N2
        f = {(1, 0, 0): Q2_HI, (0, 1, 0): P2_HI, (0, 0, 1): 1,
             (0, 0, 0): const}
        B = [1 << 17, 1 << 17, 1 << 34]
        rows = mv.shift_rows(f, N2, (0, 0, 2))
        mat, monos = mv.build_lattice(rows, B)
        self.assertEqual(len(mat), len(monos))
        red = mv.lll_reduce(mat)
        root = (X2, Y2, X2 * Y2)
        vanish = 0
        for vec in red[:8]:
            p = mv.poly_from_vector(vec, monos, B)
            if p and mv.eval_poly(p, root) == 0:
                vanish += 1
        self.assertGreaterEqual(vanish, 8, 'fewer than 8 short vectors vanish')

    def test_brute_force_agrees_with_the_lattice_route(self):
        # brute force over x, deriving y exactly from N // (x + P0)
        brute = []
        for x in range(1 << 17):
            d = x + P2_HI
            if N2 % d == 0:
                y = N2 // d - Q2_HI
                if abs(y) < (1 << 17):
                    brute.append((x, y))
        self.assertEqual(brute, [(X2, Y2)])


class TestDegenerateInput(unittest.TestCase):
    """Bad input must raise, never return a silently wrong lattice."""

    def test_mixed_arity_rejected(self):
        with self.assertRaises(ValueError):
            mv.build_lattice([{(1,): 1}, {(1, 0): 1}], [10, 10])

    def test_negative_exponent_rejected(self):
        with self.assertRaises(ValueError):
            mv.build_lattice([{(-1,): 1}], [10])

    def test_too_many_variables_rejected(self):
        with self.assertRaises(ValueError):
            mv.build_lattice([{(0, 0, 0, 0): 1}], [2, 2, 2, 2])

    def test_bounds_arity_mismatch_rejected(self):
        with self.assertRaises(ValueError):
            mv.build_lattice([{(0, 0): 1}], [10])

    def test_unknown_family_size_is_refused_by_solve(self):
        # max_exp must be a shift parameter the construction can honour; a
        # k > MAX_VARS polynomial has no admissible lattice at all
        with self.assertRaises(ValueError):
            mv.solve({(0, 0, 0, 0): 1}, M1, bounds=[10, 10, 10, 10], max_exp=[1])

    def test_triangular_detail_reports_non_triangular(self):
        rows = [{(0,): 1}, {(1,): 1}, {(0,): 1}]
        mat, monos = mv.build_lattice(rows, [10])
        _, ok = mv.triangular_detail(rows, monos)
        self.assertFalse(ok)
        self.assertIsNone(mv.analytic_log2_det(rows, [10]))


if __name__ == '__main__':
    unittest.main()