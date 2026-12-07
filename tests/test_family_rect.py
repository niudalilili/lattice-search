"""Tests for family_rect: the Boneh-Durfee rectangular baseline (x-shift only).

Run with
    python -m unittest discover -s tests -v
    python -m unittest tests.test_family_rect -v      (repo root)

The contract this file pins
---------------------------
family 'rect' = the x-shift-only family (t = 0):

    gen_rect(N, e, m) = [ x^i * f^k * e^(m-k)  for k = 0..m, i = 0..m-k ]
    dim(m) = (m+1)(m+2)/2 = 3, 6, 10, 15, 21, 28, 36, 45, 55, 66   (m = 1..10)

It IS a square lattice: the monomial span is {(a,b) : b <= a <= m}, which has
exactly (m+1)(m+2)/2 elements. What it delivers is MEASURED here, not assumed:
the margin turns negative at delta ~ 0.242 for every m (512-bit and 1024-bit),
i.e. worse than Boneh-Durfee's 0.2929 and barely above Wiener's 0.25. The
'naive bound reaches 1/2' folklore does not survive the constant term -- see
FR.rect_delta_limit for the closed form that reproduces the measurements.

The negative result is kept next to it: gen_rect_raw() builds the whole
rectangle {i+j <= m-k}, which has (m+1)(m+2)(m+3)/6 rows over only
(m+1)(m+2)/2 monomials. That is not a lattice basis, and both model.score()
and lattice.log2_abs_det() must RAISE on it rather than return a padded +inf.

Runtime: a 512-bit instance plus smaller ones; the delta_max bisection below
is restricted to 512-bit and m <= 6 so the file stays quick (~3 s total).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_rect as FR  # noqa: E402
from lattice_search import lattice, shift  # noqa: E402
from lattice_search.instance import gen_rsa  # noqa: E402
from lattice_search.model import Instance, Shift, build_matrix, score  # noqa: E402


_CACHE = {}


def inst(bits=512, delta=0.25, seed=7):
    key = (bits, delta, seed)
    if key not in _CACHE:
        _CACHE[key] = gen_rsa(bits, delta=delta, seed=seed)
    return _CACHE[key]


def scored_at(bits, m, delta, seed=7):
    """Margin of the x-shift family for (bits, m, delta)."""
    i = inst(bits, 0.25, seed)[0]
    ii = Instance(N=i.N, e=i.e, delta=delta, X=1 << int(bits * delta), Y=i.Y)
    return score(ii, FR.gen_rect(i.N, i.e, m), m=m)


def bisect_delta_max(bits, m, seed=7, lo=0.05, hi=0.75, tol=1e-3):
    """Largest delta with margin > 0 (margin is strictly decreasing in delta)."""
    if scored_at(bits, m, hi, seed).margin > 0:
        return hi
    if scored_at(bits, m, lo, seed).margin <= 0:
        return lo
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if scored_at(bits, m, mid, seed).margin > 0:
            lo = mid
        else:
            hi = mid
    return lo


class TestRegistration(unittest.TestCase):
    def test_rect_is_registered(self):
        self.assertIn('rect', shift.FAMILIES)
        self.assertIs(shift.FAMILIES['rect'], FR.gen_rect)

    def test_generate_dispatch(self):
        i = inst()[0]
        sh = shift.generate('rect', i.N, i.e, m=3)
        self.assertEqual(len(sh), 10)
        for s in sh:
            self.assertIsInstance(s, Shift)
            self.assertIsInstance(s.poly, dict)


class TestDimension(unittest.TestCase):
    def test_dim_formula(self):
        """dim(m) = (m+1)(m+2)/2 -- 3, 6, 10, 15, 21, 28, 36, 45, 55, 66."""
        want = {1: 3, 2: 6, 3: 10, 4: 15, 5: 21, 6: 28,
                7: 36, 8: 45, 9: 55, 10: 66}
        for m, d in want.items():
            self.assertEqual(FR.rect_dim(m), d, 'm=%d' % m)
            self.assertEqual(sum(FR.rect_count_by_k(m)), d, 'm=%d' % m)

    def test_generated_rows_match_dim(self):
        i = inst()[0]
        for m in range(1, 11):
            sh = FR.gen_rect(i.N, i.e, m)
            self.assertEqual(len(sh), FR.rect_dim(m), 'm=%d' % m)

    def test_m1_has_three_rows(self):
        i = inst()[0]
        self.assertEqual(len(FR.gen_rect(i.N, i.e, 1)), 3)

    def test_rows_equal_monomials(self):
        """The whole point: rows == columns for every m."""
        i = inst()[0]
        for m in range(1, 11):
            rows, monos = build_matrix(i, FR.gen_rect(i.N, i.e, m))
            self.assertEqual(len(rows), len(monos), 'm=%d' % m)
            self.assertEqual(sorted(monos), FR.leading_monomials(m), 'm=%d' % m)

    def test_miss_above_max_m(self):
        i = inst()[0]
        with self.assertRaises(ValueError):
            FR.gen_rect(i.N, i.e, FR.MAX_M + 1)


class TestRootConvention(unittest.TestCase):
    """The root is (k, p+q); p+q-1 is NOT a root (measured 15/15)."""

    def test_f_vanishes_at_p_plus_q(self):
        for bits in (256, 512):
            for seed in (1, 2, 3):
                i, sec = inst(bits, 0.25, seed)
                self.assertEqual(sec.y0, sec.p + sec.q)
                self.assertEqual((sec.k * (i.N + 1 - sec.y0) + 1) % i.e, 0)

    def test_f_equals_k_at_p_plus_q_minus_1(self):
        for bits in (256, 512):
            for seed in (1, 2, 3):
                i, sec = inst(bits, 0.25, seed)
                y_bad = sec.p + sec.q - 1
                v = (sec.k * (i.N + 1 - y_bad) + 1) % i.e
                self.assertNotEqual(v, 0)
                self.assertEqual(v, sec.k % i.e)

    def test_every_shift_vanishes_mod_e_m_at_the_root(self):
        i, sec = inst(256, 0.25, 11)
        for m in (2, 3):
            em = i.e ** m
            for s in FR.gen_rect(i.N, i.e, m):
                val = sum(c * (sec.k ** a) * (sec.y0 ** b)
                          for (a, b), c in s.poly.items())
                val *= i.e ** s.e_power
                self.assertEqual(val % em, 0, 'm=%d shift %s' % (m, s.tag))


class TestHandDeterminant(unittest.TestCase):
    """G1: an independently written det formula vs the exact determinant."""

    def test_hand_formula_matches_exact_det(self):
        i = inst()[0]
        for m in (2, 3, 4, 5, 6):
            for delta in (0.20, 0.29):
                X = 1 << int(512 * delta)
                ii = Instance(N=i.N, e=i.e, delta=delta, X=X, Y=i.Y)
                rows, _ = build_matrix(ii, FR.gen_rect(i.N, i.e, m))
                exact = lattice.log2_abs_det(rows)
                hand = FR.rect_log2_det(m, i.e, X, i.Y, i.N)
                self.assertLess(abs(exact - hand) / exact, 1e-9,
                                'm=%d delta=%s' % (m, delta))

    def test_m1_matrix_is_triangular_and_det_matches(self):
        """m = 1 is a 3x3 basis: check it entry by entry, then its det."""
        i = inst()[0]
        e, N, X, Y = int(i.e), int(i.N), int(i.X), int(i.Y)
        self.assertEqual(X, 1 << int(512 * i.delta))   # X is what build_matrix uses
        shifts = FR.gen_rect(i.N, i.e, 1)
        rows, monos = build_matrix(i, shifts)
        self.assertEqual(len(rows), 3)
        self.assertEqual(monos, [(0, 0), (1, 0), (1, 1)])
        idx = {mn: c for c, mn in enumerate(monos)}
        # rows: e*f, e*x*f, f   ->   only the diagonal is non-zero:
        #   constant column e, x column e*X, y column -Y
        hand = [[0] * 3 for _ in range(3)]
        hand[0][idx[(0, 0)]] = e          # e * f, constant term
        hand[1][idx[(1, 0)]] = e * X      # e * x * f, x term
        hand[2][idx[(0, 0)]] = 1          # f itself
        hand[2][idx[(1, 0)]] = (N + 1) * X
        hand[2][idx[(1, 1)]] = -X * Y
        self.assertEqual(hand, rows)
        # expand by the only non-zero term of the last row's column 3
        det = e * (e * X) * (-X * Y)
        self.assertEqual(abs(det), e * e * X * X * Y)
        self.assertAlmostEqual(math.log2(abs(det)),
                               lattice.log2_abs_det(rows), places=6)
        self.assertAlmostEqual(FR.rect_log2_det(1, e, X, Y, N),
                               math.log2(abs(det)), places=6)

    def test_m1_margin_is_pinned(self):
        i = inst(1024, 0.25, 7)[0]
        sc = score(i, FR.gen_rect(i.N, i.e, 1), m=1)
        self.assertEqual(sc.dim, 3)
        self.assertLess(sc.margin, 0.0)


class TestNegativeResult(unittest.TestCase):
    """gen_rect_raw is over-determined: the scorers must RAISE, not pad."""

    def test_raw_is_not_square(self):
        i = inst()[0]
        for m in (2, 3, 4, 5):
            rows, monos = build_matrix(i, FR.gen_rect_raw(i.N, i.e, m))
            self.assertGreater(len(rows), len(monos), 'm=%d' % m)
            self.assertEqual(len(rows), FR.raw_dim(m), 'm=%d' % m)

    def test_score_raises(self):
        i = inst()[0]
        for m in (2, 3, 4):
            with self.assertRaises(ValueError, msg='m=%d' % m):
                score(i, FR.gen_rect_raw(i.N, i.e, m), m=m)

    def test_log2_abs_det_raises_on_rectangular(self):
        i = inst()[0]
        rows, _ = build_matrix(i, FR.gen_rect_raw(i.N, i.e, 2))
        with self.assertRaises(ValueError):
            lattice.log2_abs_det(rows)

    def test_padded_score_never_appears(self):
        """The old +inf artefact must not come back through any public path."""
        i = inst()[0]
        with self.assertRaises(ValueError):
            score(i, FR.gen_rect_raw(i.N, i.e, 3), m=3)


class TestDeltaMax(unittest.TestCase):
    """The baseline reaches the naive bound: delta_max -> 1/2, not 0.2929."""

    def test_margin_at_029_is_negative(self):
        """At delta = 0.2929 (the BD bound) the naive family still fails."""
        for bits in (512, 1024):
            for m in (2, 3, 4, 6):
                sc = scored_at(bits, m, 0.29)
                self.assertLess(sc.margin, 0.0,
                                '%d-bit m=%d: %s' % (bits, m, sc))

    def test_delta_max_is_about_a_quarter(self):
        """Measured delta_max ~ 0.242 for every m >= 2 (512-bit, seed 7)."""
        for m in (2, 3, 4, 5, 6):
            d = bisect_delta_max(512, m)
            self.assertAlmostEqual(d, 0.242, delta=0.01,
                                   msg="m=%d delta_max=%s" % (m, d))

    def test_delta_max_equals_the_hand_formula(self):
        """The bisection must agree with the closed form from rect_log2_det."""
        i = inst()[0]
        LN = math.log2(i.N)
        for m in (2, 3, 4):
            rows, tot = FR.rect_exponents(m)
            sr, sa, sb, dim = tot["sum_r"], tot["sum_a"], tot["sum_b"], tot["dim"]
            base = sr * math.log2(i.e) + sb * math.log2(i.Y)
            pred = (m * math.log2(i.e) - base / dim - (dim - 1) / 4.0) * dim / (sa * LN)
            self.assertAlmostEqual(bisect_delta_max(512, m), pred, delta=2e-3,
                                   msg="m=%d" % m)

    def test_margin_increases_with_m_at_fixed_delta(self):
        """At a feasible delta the margin grows with m (the classic G2 shape)."""
        prev = None
        for m in (2, 3, 4, 6, 8):
            mg = scored_at(512, m, 0.20).margin
            self.assertGreater(mg, 0.0, "m=%d" % m)
            if prev is not None:
                self.assertGreater(mg, prev, "m=%d" % m)
            prev = mg


if __name__ == '__main__':
    unittest.main()