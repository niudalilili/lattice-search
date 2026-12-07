"""Tests for family_rect: the Boneh-Durfee rectangular (triangle) shift family.

Run with
    python -m unittest discover -s tests -v
    python -m unittest tests.test_family_rect -v      (repo root)

What is pinned, and why
-----------------------
* Registration: 'rect' appears in shift.FAMILIES and dispatches to gen_rect.
* Row count: dim(m) = (m+1)(m+2)(m+3)/6 = 4, 10, 20, 35, 56, 84, 120, ...
  checked against the generator for m = 0..10, with a time bound.
* G1 hand determinant at m = 1 (the only square size): the 4x4 matrix is
  rebuilt entry by entry from f(x,y) and compared with build_matrix, and its
  determinant -(e^3) X Y^2 is compared with lattice.log2_abs_det.
* Rank deficiency for m >= 2: exact rational rank == number of monomials,
  i.e. rows - rank == m(m+1)(m+2)/6; the generator refuses m >= 2 rather
  than return shifts whose padded score is +inf.
* The brief's root y0 = p+q-1 does not make f vanish mod e (f == k mod e on
  every instance sampled); the correct small root is y0 = p+q-2 = N+1-phi.
* Every shift really is 0 mod e^m at the correct root.
* The m = 1 margin is pinned (-130.49 bits on a 1024-bit instance), so a
  change in the family or in the scorer fails loudly.
* The e-power convention is pinned: -130.49 / +125.06 / +636.16 bits for
  e^(m-k) on all rows / on x-rows only / on no rows.

Runtime: one 1024-bit instance (cached), three 512-bit ones, well under 5 s.
"""
import math
import os
import sys
import time
import unittest
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_rect as FR  # noqa: E402
from lattice_search import lattice, shift  # noqa: E402
from lattice_search.instance import gen_rsa  # noqa: E402
from lattice_search.model import Shift, build_matrix, score  # noqa: E402


def _rank(rows):
    """Exact rank over Q (rational Gaussian elimination)."""
    if not rows:
        return 0
    M = [[Fraction(x) for x in r] for r in rows]
    n, w = len(M), len(M[0])
    rk = 0
    for c in range(w):
        piv = next((i for i in range(rk, n) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][c]
        for i in range(rk + 1, n):
            if M[i][c] != 0:
                f = M[i][c] / pv
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk


_CACHE = {}


def inst(bits=1024, delta=0.25, seed=2024):
    key = (bits, delta, seed)
    if key not in _CACHE:
        _CACHE[key] = gen_rsa(bits, delta=delta, seed=seed)
    return _CACHE[key]


class TestRegistration(unittest.TestCase):
    def test_rect_is_registered(self):
        self.assertIn('rect', shift.FAMILIES)
        self.assertIs(shift.FAMILIES['rect'], FR.gen_rect)

    def test_generate_dispatch(self):
        i = inst()[0]
        sh = shift.generate('rect', i.N, i.e, m=1)
        self.assertEqual(len(sh), 4)
        for s in sh:
            self.assertIsInstance(s, Shift)
            self.assertIsInstance(s.poly, dict)


class TestDimension(unittest.TestCase):
    def test_row_formula(self):
        """dim(m) = (m+1)(m+2)(m+3)/6 -- the tetrahedral number."""
        table = {0: 1, 1: 4, 2: 10, 3: 20, 4: 35, 5: 56,
                 6: 84, 7: 120, 8: 165, 9: 220, 10: 286}
        for m, want in table.items():
            self.assertEqual(FR.rect_dim(m), want);
            self.assertEqual(sum(FR.rect_count_by_k(m)), want)

    def test_generated_rows_match_formula(self):
        i = inst()[0]
        for m in range(0, 11):
            t0 = time.time()
            sh = FR.gen_rect_raw(i.N, i.e, m)
            dt = time.time() - t0
            self.assertEqual(len(sh), FR.rect_dim(m), 'm=%d' % m)
            self.assertLess(dt, 5.0, 'generation for m=%d took %.2fs' % (m, dt))

    def test_brief_root_is_off_by_one(self):
        """f(k, p+q-1) == k mod e; the small root is y = N+1-phi."""
        for bits in (256, 512):
            for seed in (1, 2, 3):
                i, sec = inst(bits, 0.25, seed)
                k = sec.k
                yb = sec.p + sec.q - 1
                yc = i.N + 1 - (sec.p - 1) * (sec.q - 1)   # = p+q-2 for RSA
                fb = (k * (i.N + 1 - yb) + 1) % i.e
                fc = (k * (i.N + 1 - yc) + 1) % i.e
                self.assertNotEqual(fb, 0)
                self.assertEqual(fb, k % i.e)
                self.assertEqual(fc, 0)
                self.assertNotEqual(yc, yb)
                # |y0| may slightly exceed the 2*sqrt(N) convention, but it is
                # still O(N^(1/2)), i.e. the same exponent class
                self.assertLess(yc.bit_length(), i.Y.bit_length() + 2)

    def test_every_shift_vanishes_mod_e_m_at_the_root(self):
        i, sec = inst(256, 0.25, 11)
        m = 2
        x0 = sec.k
        y0 = i.N + 1 - (sec.p - 1) * (sec.q - 1)   # the correct root
        em = i.e ** m
        for s in FR.gen_rect_raw(i.N, i.e, m):
            val = sum(c * (x0 ** a) * (y0 ** b) for (a, b), c in s.poly.items())
            val *= i.e ** s.e_power
            self.assertEqual(val % em, 0, 'shift %s not 0 mod e^%d' % (s.tag, m))


class TestRankDeficiency(unittest.TestCase):
    """The rectangle as specified is not a lattice above m = 1."""

    def test_closed_form_excess(self):
        for m in range(0, 11):
            self.assertEqual(FR.span_dim(m), (m + 1) * (m + 2) // 2)
            self.assertEqual(FR.row_rank(m), m * (m + 1) * (m + 2) // 6)
        self.assertEqual(FR.row_rank(0), 0)
        self.assertEqual(FR.row_rank(2), 4)
        self.assertEqual(FR.row_rank(4), 20)
        self.assertEqual(FR.row_rank(10), 220)

    def test_exact_rank_equals_monomial_span(self):
        """The rows are independent apart from the surplus: rank == #monomials."""
        from lattice_search.model import Instance
        i = inst()[0]
        # the rank is the same for every reasonable Y (checked with
        # 2*sqrt(N)+1, phi+2, 2^512 and 2^520 in the measurement script)
        for m in (1, 2, 3, 4):
            ii = Instance(N=i.N, e=i.e, delta=i.delta, X=i.X, Y=i.Y)
            rows, monos = build_matrix(ii, FR.gen_rect_raw(i.N, i.e, m))
            self.assertEqual(len(rows), FR.rect_dim(m))
            self.assertEqual(_rank(rows), len(monos), 'm=%d' % m)
            if m == 1:
                # 4 rows over the 4 monomials (0,0),(0,1),(1,0),(1,1): square
                self.assertEqual(len(monos), len(rows))
            else:
                # MORE rows than monomials -> no square minor -> not a lattice
                self.assertGreater(len(rows), len(monos), 'm=%d' % m)
                # measured surplus rows (m = 2: 1, m = 3: 4, m = 4: 10)
                self.assertEqual(len(rows) - len(monos),
                                 {2: 1, 3: 4, 4: 10}[m])

    def test_generator_refuses_invalid_sizes(self):
        i = inst()[0]
        for m in (2, 3, 4, 6, 10):
            with self.assertRaises(ValueError):
                FR.gen_rect(i.N, i.e, m)
        with self.assertRaises(ValueError):
            shift.generate('rect', i.N, i.e, m=4)

    def test_m1_is_square(self):
        i = inst()[0]
        rows, monos = build_matrix(i, FR.gen_rect(i.N, i.e, 1))
        self.assertEqual(len(rows), 4)
        self.assertEqual(len(monos), 4)

    def test_padded_score_is_infinite_not_a_bound(self):
        """Padding to square does not rescue it: the determinant collapses."""
        i = inst()[0]
        for m in (2, 3, 4):
            sc = FR.score_rect(i, FR.gen_rect_raw(i.N, i.e, m), m)
            self.assertEqual(sc.log2_det, float('-inf'))
            self.assertEqual(sc.margin, float('inf'))

    def test_full_rectangle_diagnostic(self):
        i = inst()[0]
        for m in (1, 2, 3):
            sq = FR.gen_rect_square(i.N, i.e, m)
            self.assertGreaterEqual(len(sq), FR.rect_dim(m))
        sc = FR.score_rect(i, FR.gen_rect_square(i.N, i.e, 2), 2)
        self.assertEqual(sc.margin, float('inf'))


class TestHandDeterminant(unittest.TestCase):
    """G1: recompute log2|det L| by hand for the only square size, m = 1."""

    def test_m1_matrix_and_determinant_by_hand(self):
        i = inst()[0]
        e, N, X, Y = int(i.e), int(i.N), int(i.X), int(i.Y)
        rows, monos = build_matrix(i, FR.gen_rect(i.N, i.e, 1))
        self.assertEqual(monos, [(0, 0), (0, 1), (1, 0), (1, 1)])
        idx = {mn: c for c, mn in enumerate(monos)}
        #   x^0 y^0 f^1 e -> constant  e            (x = 0, y = 0 in the
        #   y       f^1 e ->                     monomial scaling of the
        #   x       f^1 e ->                     constant term of f)
        #   x^0 y^0 f^0 -> 1, x*(N+1) -> (N+1)X, -x*y -> -X*Y
        hand = [[0] * 4 for _ in range(4)]
        hand[0][idx[(0, 0)]] = e
        hand[1][idx[(0, 1)]] = e * Y
        hand[2][idx[(1, 0)]] = e * X
        hand[3][idx[(0, 0)]] = 1
        hand[3][idx[(1, 0)]] = (N + 1) * X
        hand[3][idx[(1, 1)]] = -X * Y
        self.assertEqual(hand, rows)
        det = e * (e * Y) * (e * X) * (-X * Y)
        self.assertEqual(det, -(e ** 3) * X * X * Y * Y)
        self.assertAlmostEqual(math.log2(abs(det)),
                               lattice.log2_abs_det(rows), places=6)

    def test_m1_score_is_pinned(self):
        i = inst()[0]
        sc = score(i, FR.gen_rect(i.N, i.e, 1), m=1)
        self.assertEqual(sc.dim, 4)
        self.assertAlmostEqual(sc.margin, -130.49, places=1)
        self.assertFalse(sc.ok)


class TestEPowerConvention(unittest.TestCase):
    """The same shift set scored under three e-power conventions."""

    @staticmethod
    def _variant(shifts, keep):
        out = []
        for s in shifts:
            if keep == 'all':
                ep = s.e_power
            elif keep == 'x':
                ep = s.e_power if s.tag.startswith('x') else 0
            else:
                ep = 0
            out.append(Shift(s.poly, e_power=ep, tag=s.tag))
        return out

    def test_three_conventions(self):
        i = inst()[0]
        sh = FR.gen_rect(i.N, i.e, 1)
        got = {k: FR.score_rect(i, self._variant(sh, k), 1).margin
               for k in ('all', 'x', 'none')}
        self.assertAlmostEqual(got['all'], -130.49, places=1)
        self.assertAlmostEqual(got['x'], 125.06, places=1)
        self.assertAlmostEqual(got['none'], 636.16, places=1)
        self.assertLess(got['all'], got['x'])
        self.assertLess(got['x'], got['none'])


class TestBaselineNumbers(unittest.TestCase):
    """Numbers the report cites; they must not drift silently."""

    def test_margin_at_fixed_delta(self):
        for delta, want in ((0.10, -27.81), (0.20, -53.68), (0.25, -66.64)):
            i = inst(512, delta, 7)[0]
            sc = score(i, FR.gen_rect(i.N, i.e, 1), m=1)
            self.assertAlmostEqual(sc.margin, want, delta=0.6,
                                   msg='delta=%s' % delta)

    def test_margin_decreases_with_delta(self):
        prev = None
        for delta in (0.10, 0.15, 0.20, 0.25):
            i = inst(512, delta, 7)[0]
            m = score(i, FR.gen_rect(i.N, i.e, 1), m=1).margin
            if prev is not None:
                self.assertLess(m, prev, 'not decreasing at delta=%s' % delta)
            prev = m

    def test_baseline_never_positive(self):
        """On every sampled instance the m=1 baseline stays negative."""
        for bits in (256, 512):
            for delta in (0.05, 0.20, 0.28):
                i = inst(bits, delta, bits + int(delta * 100))[0]
                sc = score(i, FR.gen_rect(i.N, i.e, 1), m=1)
                self.assertFalse(sc.ok, '%d-bit delta=%s: %s' % (bits, delta, sc))


class DenseShiftSetDiagnostic(unittest.TestCase):
    """dense_shift_set: better than the rectangle, still not a fix."""

    def test_square_at_m1_and_deficient_after(self):
        i = inst()[0]
        for m in (1, 2, 3, 4):
            rows, monos = build_matrix(i, FR.dense_shift_set(i.N, i.e, m))
            rk = _rank(rows)
            self.assertEqual(rk, len(monos))
            if m == 1:
                self.assertEqual(len(rows), len(monos))
            else:
                self.assertGreater(len(rows), len(monos), 'm=%d' % m)


if __name__ == '__main__':
    unittest.main()