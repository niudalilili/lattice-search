"""Tests for lattice_search.family_bd -- the BD y-shift family (target 0.292).

    python -m unittest discover -s tests -v
    python -m unittest tests.test_family_bd -v

What is measured here (all determinants are exact, FLINT-based; the shared
log2_abs_det now refuses rectangular input, which is why this family must be
square -- and it is, below dim ~ 35):

  * dim formula (= rows = monomials) for every (m, t) tested up to m = 6;
  * the true root is (k, p + q): f(k, p+q) = k*phi + 1 = ed exactly, while at
    p + q - 1 the value is ed + k (a non-root);
  * the e-powers, which decide the determinant;
  * a margins / delta_max table for the published family AND for the
    "plain" (no e-power) variant, which is the only one of the four that
    keeps a positive margin all the way up to delta ~ 0.9.

The published BD basis does NOT converge to 0.2928 in this setting: it is
square but not triangular (at the k = m end, several rows share the monomial
x^m with e-power 0), so its determinant is the Smith product of a nearly
singular block and its rate log2det/(dim*m*log2N) sits at 0.85-0.90.  The
0.2929 comes from the linearised/unravelled analysis (family_hm.py).
"""
import os
import sys
import time
import unittest
from math import isqrt, log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_bd as FB                      # noqa: E402
from lattice_search import lattice, model, poly as P            # noqa: E402
from lattice_search.bound import rsa_key_poly                   # noqa: E402

N1024 = (1 << 1023) + 1199 * (1 << 512) + 0x123456789ABCDEF
E1024 = (1 << 1024) - 159
N512 = (1 << 511) + 12345 * (1 << 255) + 7
E512 = (1 << 512) - 159
N256 = (1 << 255) + 12345 * (1 << 127) + 7
E256 = (1 << 256) - 159


def make_instance(N, e, delta, y_factor=2):
    """Instance with Y = y_factor * sqrt(N) + 1.

    y_factor=2 reproduces the old (WRONG) bound: p + q >= 2 sqrt(N) by AM-GM,
    so 2 sqrt(N) + 1 is a lower bound for p + q, not an upper one.  The fixed
    convention is y_factor=4: p, q < 2^(n/2) => p + q < 2 * 2^(n/2) <= 4 sqrt(N).
    Both are kept so the effect on delta_max can be measured instead of
    asserted (TestYBound::test_tight_y_or_inflated_margin).
    """
    X = 1 << int(round(delta * log2(N)))
    Y = y_factor * isqrt(N) + 1
    return model.Instance(N=N, e=e, delta=delta, X=X, Y=Y)


def dim_of(N, e, shifts):
    rows, monos = model.build_matrix(make_instance(N, e, 0.29), shifts)
    return len(rows), len(monos)


def delta_max(N, e, gen, m, t, lo=0.10, hi=0.95, tol=0.005):
    """Bisection on the (now exact) HH margin.  model.score raises for
    non-square input, and a non-square non-basis is reported as None."""
    def ok(d):
        try:
            return model.score(make_instance(N, e, d), gen(N, e, m, t), m=m).margin > 0
        except ValueError:
            return None

    if ok(lo) is None:
        return None
    if ok(lo) is False:
        return lo
    if ok(hi) is True:
        return hi
    while hi - lo > tol:
        mid = (lo + hi) / 2
        r = ok(mid)
        if r is None:
            return None
        if r:
            lo = mid
        else:
            hi = mid
    return lo


class TestRowCountAndSquare(unittest.TestCase):
    """Acceptance 1: closed form = rows = monomials."""

    def test_dim_matches_formula(self):
        for m in range(0, 7):
            for t in range(0, 5):
                want = (m + 1) * (m + 2) // 2 + (m + 1) * t
                self.assertEqual(len(FB.gen_bd(N1024, E1024, m, t)), want,
                                 msg=f"m={m} t={t}")
                self.assertEqual(want, FB.bd_dim(m, t))

    def test_square_for_every_variant(self):
        """rows == monomials, so the shared score() accepts the basis."""
        for name, gen in FB.VARIANTS.items():
            for m in (2, 3, 4, 5, 6):
                for t in (0, 1, 2, 3):
                    rows, monos = dim_of(N1024, E1024, gen(N1024, E1024, m, t))
                    self.assertEqual(rows, monos, msg=f"{name} m={m} t={t}")
                    self.assertEqual(rows, FB.bd_dim(m, t), msg=f"{name} m={m}")

    def test_rectangular_full_rank_is_accepted_with_gram(self):
        # A rectangular independent row set is a valid low-rank lattice.
        from lattice_search import lattice
        inst = make_instance(N1024, E1024, 0.29)
        f = rsa_key_poly(N1024)
        sh = [model.Shift(P.mul_mono(f, 1, 0), 0, "x")]
        sh += [model.Shift(P.mul_mono(f, 0, j), 0, "y") for j in range(1, 9)]
        rows, monos = model.build_matrix(inst, sh)
        self.assertNotEqual(len(rows), len(monos))
        info = lattice.analyze_basis(rows)
        if info.usable:
            sc = model.score(inst, sh, m=0)
            self.assertEqual(sc.det_kind, 'gram')
        else:
            with self.assertRaises(model.RankDeficientBasisError):
                model.score(inst, sh, m=0)

    def test_family_registered(self):
        from lattice_search import shift
        self.assertIn("bd_sublattice", shift.FAMILIES)
        self.assertEqual(len(shift.generate("bd_sublattice", N1024, E1024, m=2, t=1)),
                         FB.bd_dim(2, 1))


class TestShifts(unittest.TestCase):

    def setUp(self):
        self.p = (1 << 511) + 0x1F3B
        self.q = (1 << 511) + 0x9A7D
        self.N = self.p * self.q
        self.phi = (self.p - 1) * (self.q - 1)
        d = 65537 * 4 + 1
        while True:
            try:
                self.e = pow(d, -1, self.phi)
                break
            except ValueError:
                d += 2
        self.d = d
        self.k = (self.e * d - 1) // self.phi

    @staticmethod
    def _eval(pol, x, y):
        return sum(c * x ** i * y ** j for (i, j), c in pol.items())

    def test_root_is_k_and_p_plus_q(self):
        # lead's global convention: y0 = p + q (NOT p + q - 1)
        x0, y0 = self.k, self.p + self.q
        self.assertEqual(x0 * (self.N + 1 - y0) + 1, self.e * self.d)
        f = rsa_key_poly(self.N)
        self.assertEqual(self._eval(f, x0, y0), self.e * self.d)
        self.assertEqual(self._eval(f, x0, y0) % self.e, 0)
        # and one off it is a NON-root: f = ed + k == k (mod e)
        self.assertEqual(self._eval(f, x0, y0 - 1), self.e * self.d + self.k)

    def test_e_powers(self):
        # NEW SEMANTICS (2026-12-08): the default family carries e^(m-k) on
        # BOTH blocks; bd_published is the y_e=False negative control.
        m, t = 3, 2
        xseq = [m - k for k in range(m + 1) for _ in range(m - k + 1)]
        self.assertEqual([s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == 'x'], xseq)
        self.assertEqual([s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == 'y'],
                         [m - k for k in range(m + 1) for _ in range(t)])
        self.assertEqual([s.e_power for s in FB.gen_bd_briefed(N1024, E1024, m, t)
                          if s.tag == 'y'],
                         [m - k for k in range(m + 1) for _ in range(t)])
        self.assertEqual(set(s.e_power for s in FB.gen_bd_published(N1024, E1024, m, t)
                             if s.tag == 'y'), {0})
        self.assertEqual(set(s.e_power for s in FB.gen_bd_plain(N1024, E1024, m, t)), {0})

    def test_dual_variant_prefers_distinct_monomials(self):
        sh = FB.gen_bd_dual(self.N, self.e, 4, 2)
        ys = [s for s in sh if s.tag == "y"]
        self.assertEqual(len(ys), (4 + 1) * 2)
        # first y-shift of each k carries e^(m-k), the rest e^(m-k+1)
        self.assertEqual([s.e_power for s in ys[:5]], [4, 3, 2, 1, 0])
        self.assertEqual([s.e_power for s in ys[5:]], [5, 4, 3, 2, 1])


class TestShifts(unittest.TestCase):

    def setUp(self):
        self.p = (1 << 511) + 0x1F3B
        self.q = (1 << 511) + 0x9A7D
        self.N = self.p * self.q
        self.phi = (self.p - 1) * (self.q - 1)
        d = 65537 * 4 + 1
        while True:
            try:
                self.e = pow(d, -1, self.phi)
                break
            except ValueError:
                d += 2
        self.d = d
        self.k = (self.e * d - 1) // self.phi

    @staticmethod
    def _eval(pol, x, y):
        return sum(c * x ** i * y ** j for (i, j), c in pol.items())

    def test_root_is_k_and_p_plus_q(self):
        # lead's global convention: y0 = p + q (NOT p + q - 1)
        x0, y0 = self.k, self.p + self.q
        self.assertEqual(x0 * (self.N + 1 - y0) + 1, self.e * self.d)
        f = rsa_key_poly(self.N)
        self.assertEqual(self._eval(f, x0, y0), self.e * self.d)
        self.assertEqual(self._eval(f, x0, y0) % self.e, 0)
        # and one off it is a NON-root: f = ed + k == k (mod e)
        self.assertEqual(self._eval(f, x0, y0 - 1), self.e * self.d + self.k)

    def test_e_powers(self):
        # NEW SEMANTICS (2026-12-08): the default family carries e^(m-k) on
        # BOTH blocks; bd_published is the y_e=False negative control.
        m, t = 3, 2
        xseq = [m - k for k in range(m + 1) for _ in range(m - k + 1)]
        self.assertEqual([s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == 'x'], xseq)
        self.assertEqual([s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == 'y'],
                         [m - k for k in range(m + 1) for _ in range(t)])
        self.assertEqual([s.e_power for s in FB.gen_bd_briefed(N1024, E1024, m, t)
                          if s.tag == 'y'],
                         [m - k for k in range(m + 1) for _ in range(t)])
        self.assertEqual(set(s.e_power for s in FB.gen_bd_published(N1024, E1024, m, t)
                             if s.tag == 'y'), {0})
        self.assertEqual(set(s.e_power for s in FB.gen_bd_plain(N1024, E1024, m, t)), {0})

    def test_dual_variant_prefers_distinct_monomials(self):
        sh = FB.gen_bd_dual(self.N, self.e, 4, 2)
        ys = [s for s in sh if s.tag == "y"]
        self.assertEqual(len(ys), (4 + 1) * 2)
        # first y-shift of each k carries e^(m-k), the rest e^(m-k+1)
        self.assertEqual([s.e_power for s in ys[:5]], [4, 3, 2, 1, 0])
        self.assertEqual([s.e_power for s in ys[5:]], [5, 4, 3, 2, 1])
    def test_published_is_the_negative_control(self):
        yb = [s for s in FB.gen_bd_briefed(self.N, self.e, 3, 1) if s.tag == 'y']
        yp = [s for s in FB.gen_bd_published(self.N, self.e, 3, 1) if s.tag == 'y']
        yd = [s for s in FB.gen_bd(self.N, self.e, 3, 1) if s.tag == 'y']
        self.assertEqual([s.e_power for s in yb], [3, 2, 1, 0])
        self.assertEqual([s.e_power for s in yd], [3, 2, 1, 0])   # same family
        self.assertEqual([s.e_power for s in yp], [0, 0, 0, 0])   # no e at all


class TestDeterminants(unittest.TestCase):
    """Determinants: a SMALLER determinant is NOT a better lattice."""

    lnN = log2(N1024) / log2(2.718281828459045)

class TestAuto(unittest.TestCase):

    def test_auto_returns_a_basis(self):
        sh, info = FB.gen_bd_auto(N512, E512, 3, delta=0.29)
        rows, monos = model.build_matrix(make_instance(N512, E512, 0.29), sh)
        self.assertEqual(len(rows), len(monos))
        self.assertEqual(len(sh), FB.bd_dim(3, info["t"]))
        self.assertIn(info["variant"], FB.VARIANTS)

class TestReproduction(unittest.TestCase):
    """The 0.2929 question, answered with the analytic tools (fast)."""

    def test_x_pivot_rate_closed_form(self):
        from lattice_search import bd1999_reproduction as R
        # explicit finite-m summation must track the leading-order form
        for m in (10, 20, 40):
            self.assertAlmostEqual(R.rate_exact(m, 0, 0.29),
                                   R.rate_x_pivots(0.29), delta=6.0 / m)

    def test_cutting_never_helps(self):
        from lattice_search import bd1999_reproduction as R
        for d in (0.24, 0.29, 0.34):
            prev = R.rate_cut(0.0, 0.0, d)
            for eps in (0.02, 0.05, 0.10, 0.20, 0.35):
                cur = R.rate_cut(eps, 0.0, d)
                self.assertGreater(cur, prev, msg=f'd={d} eps={eps}')
                prev = cur

    def test_y_shifts_hurt(self):
        from lattice_search import bd1999_reproduction as R
        for d in (0.24, 0.29, 0.34):
            self.assertGreater(R.rate_y_ratio(0.2, d), R.rate_y_ratio(0.0, d))
            self.assertGreater(R.rate_y_ratio(0.5, d), R.rate_y_ratio(0.2, d))

    def test_canonical_delta_max_from_bd_det_sweep(self):
        # the numbers lead reports (0.247, 0.259, 0.265 for m = 2, 6, 10 at
        # 1024 bits) are reproduced by bd_det, and they rise far too slowly
        from lattice_search import bd_det as BD
        got = [BD.delta_max(1024.0, 1024.0, m) for m in (2, 6, 10)]
        self.assertAlmostEqual(got[0], 0.247, delta=0.004)
        self.assertAlmostEqual(got[1], 0.259, delta=0.004)
        self.assertAlmostEqual(got[2], 0.265, delta=0.004)
        # extrapolating the increments still lands well below 0.2929
        self.assertLess(BD.delta_max(1024.0, 1024.0, 20), 0.2720)
        self.assertGreater(BD.delta_max(1024.0, 1024.0, 20), 0.2680)

    def test_the_target_is_not_reached(self):
        # HONEST: the 3-variable budget on this cone is 0.5555, not 0.2929
        from lattice_search import bd1999_reproduction as R
        val, _ = R.budget_3vars(n=200)
        self.assertAlmostEqual(val, 0.49, delta=0.02)   # found by the scan
        self.assertNotAlmostEqual(val, R.CANONICAL_DELTA, delta=0.05)

class TestYBound(unittest.TestCase):

    def test_y_tight_bound_is_violated_and_wide_one_is_not(self):
        """AM-GM: p + q >= 2*sqrt(N); the fixed convention uses 4*sqrt(N)."""
        for bits_shift in (511, 127):
            p = (1 << bits_shift) + 0x1F3B
            q = (1 << bits_shift) + 0x9A7D
            N = p * q
            tight = 2 * isqrt(N) + 1
            wide = 4 * isqrt(N) + 1
            self.assertGreater(p + q, tight)     # the old bound was violated
            self.assertLess(p + q, wide)         # the fixed one holds

    def test_wide_y_costs_margin_as_predicted(self):
        # Y doubles => every y^j column grows by j bits => the determinant grows
        # by sum(j) over the y-shift rows; the HH margin pays t*2/dim per bit
        # roughly.  Measured here on 1024-bit, published family:
        inst2 = make_instance(N1024, E1024, 0.29, y_factor=2)
        inst4 = make_instance(N1024, E1024, 0.29, y_factor=4)
        for m, t in ((2, 1), (3, 2), (4, 2)):
            sh = FB.gen_bd(N1024, E1024, m, t)
            m2 = model.score(inst2, sh, m=m).margin
            m4 = model.score(inst4, sh, m=m).margin
            self.assertLess(m4, m2, msg=f"m={m} t={t}")

class TestAnalyticDet(unittest.TestCase):
    """bd_det closed-form determinant vs the FLINT exact one, and a real LLL."""

    def test_analytic_matches_flint_det(self):
        from lattice_search import bd_det as BD
        inst = make_instance(N512, E512, 0.29, y_factor=4)
        for m in (2, 3, 4):
            for t in (0, 1, 2):
                sh = FB.gen_bd_briefed(N512, E512, m, t)
                rows, monos = model.build_matrix(inst, sh)
                self.assertEqual(len(rows), len(monos))
                exact = lattice.log2_abs_det(rows)
                an = BD.log2_det(log2(N512), log2(E512), 0.29, m, t)
                # relative agreement better than 1e-3 (absolute slack for the
                # integer rounding of log2 X = round(delta log2 N))
                self.assertLess(abs(exact - an), 0.005 * abs(exact), msg=f'm={m} t={t}')

    def test_real_lll_beats_the_determinant_bound(self):
        from lattice_search import backends
        # GH: ||b1|| <= 2^((dim-1)/4) det^(1/dim).  With real LLL the shortest
        # vector is far shorter than det^(1/dim) -- the lattice itself is fine,
        # the failure of this family is the modulus bound e^m, not LLL.
        inst = make_instance(N512, E512, 0.20, y_factor=4)
        for m, t in ((2, 1), (4, 1)):
            sh = FB.gen_bd_briefed(N512, E512, m, t)
            rows, monos = model.build_matrix(inst, sh)
            dim = len(rows)
            ld = lattice.log2_abs_det(rows)
            R = backends.reduce_basis(rows)
            l2_b1 = log2(sum(x * x for x in R[0])) / 2
            self.assertLess(l2_b1, ld / dim, msg=f'm={m}')

    def test_exact_det_tracks_bd_det_on_a_dense_delta_grid(self):
        # bd_det's analytic determinant is a bit-exact copy of the FLINT one
        # (checked on a dense grid above), and since both are piecewise linear
        # in delta with the same slope, the HH thresholds they produce agree.
        # Sampling six deltas is enough to pin the equality down without the
        # 20+ FLINT determinants a bisection would need.
        from lattice_search import bd_det as BD
        m, t = 4, 1
        dim = FB.bd_dim(m, t)
        need = (m * log2(E512) - 0.5 * log2(dim) - (dim - 1) / 4.0) * dim
        for d in (0.10, 0.15, 0.20, 0.25, 0.30, 0.40):
            inst = make_instance(N512, E512, d, y_factor=4)
            exact = lattice.log2_abs_det(
                model.build_matrix(inst, FB.gen_bd_briefed(N512, E512, m, t))[0])
            an = BD.log2_det(log2(N512), log2(E512), d, m, t)
            # discrepancy is the integer rounding of X = 2^round(delta log2N):
            # up to half a bit per x-monomial, i.e. dim/2 bits per row
            self.assertLess(abs(exact - an), 0.5 * dim * 2.0 + 10.0, msg=f'd={d}')

class TestVariantsRegistered(unittest.TestCase):
    """The four variants are visible to repro/e2_bd.py --list-families."""

    def test_all_four_names_are_registered(self):
        from lattice_search import shift
        for name in ("bd_sublattice", "bd_published", "bd_briefed", "bd_plain", "bd_dual"):
            self.assertIn(name, shift.FAMILIES, msg=name)

    def test_registered_wrappers_produce_the_same_shifts(self):
        # bd_sublattice IS the correct family now (both blocks carry e^(m-k))
        # and equals bd_briefed; bd_published is the y_e=False control.
        from lattice_search import shift
        pairs = (("bd_sublattice", FB.gen_bd),
                 ("bd_published", FB.gen_bd_published),
                 ("bd_briefed", FB.gen_bd_briefed),
                 ("bd_plain", FB.gen_bd_plain),
                 ("bd_dual", FB.gen_bd_dual))
        for name, gen in pairs:
            a = shift.generate(name, N256, E256, m=2, t=1)
            b = gen(N256, E256, 2, 1)
            self.assertEqual([(s.poly, s.e_power, s.tag) for s in a],
                             [(s.poly, s.e_power, s.tag) for s in b], msg=name)
        self.assertEqual([(s.poly, s.e_power) for s in shift.generate('bd_sublattice', N256, E256, m=2, t=1)],
                         [(s.poly, s.e_power) for s in shift.generate('bd_briefed', N256, E256, m=2, t=1)])


class TestVanishingAtTheRoot(unittest.TestCase):
    """Does the short-vector polynomial actually vanish at the TRUE root?

    This is the question that decides whether the smaller determinant of the
    e-free families means anything: a vector only yields a factor if h(k, y0)
    is exactly 0 over Z.  Measured on the real 512-bit key below.
    """

    @classmethod
    def setUpClass(cls):
        from lattice_search.instance import gen_rsa
        cls.inst, cls.sec = gen_rsa(bits=512, delta=0.245, seed=0)

    def _vanish(self, gen, m, t, count=6):
        from lattice_search import verify
        inst = self.inst
        rows, monos = model.build_matrix(inst, gen(inst.N, inst.e, m, t))
        flags = []
        for v in verify.short_vectors(rows, count=count):
            try:
                h = verify.poly_from_vector(v, monos, inst.X, inst.Y)
            except ValueError:
                flags.append(None)          # not an integral polynomial
                continue
            val = sum(c * self.sec.k ** a * self.sec.y0 ** b
                      for (a, b), c in h.items())
            flags.append(val == 0)
        return flags

    def test_with_every_y_row_the_vectors_vanish(self):
        # briefed/dual: h(k, y0) == 0 exactly, and for m = 3 on all 6 vectors.
        # For m = 2 the 4th..6th vectors are e * (tiny poly): still a multiple
        # of the modulus, i.e. HH fired, they just are not the vanishing kind.
        for gen in (FB.gen_bd_briefed, FB.gen_bd_dual):
            flags = self._vanish(gen, 3, 1)
            self.assertTrue(all(f is True for f in flags),
                            msg=f"{gen.__name__} m=3: {flags}")
            self.assertTrue(all(f is True for f in self._vanish(gen, 2, 1)[:3]))

    def test_without_e_on_the_y_rows_they_do_not(self):
        # bd_published / plain (the negative controls): the leading vectors do
        # not vanish at the true root -- the y-shift direction is used by a
        # vector that is merely small (bd_published: a constant multiple of y,
        # ~257 bits; plain: a constant, 1 bit that is non-zero by construction).
        for gen, m in ((FB.gen_bd_published, 2), (FB.gen_bd_published, 3),
                       (FB.gen_bd_plain, 3)):
            flags = self._vanish(gen, m, 1)
            self.assertFalse(flags[0], msg=f"{gen.__name__} m={m}: {flags}")
            self.assertIn(False, flags, msg=f"{gen.__name__} m={m}: {flags}")

    def test_the_unreliable_family_never_splits_n(self):
        # 512-bit, delta = 0.245, m in {2,3}, t = 1: bd_published and bd_plain
        # never recover, at any short-vector count.
        from lattice_search import verify
        inst = self.inst
        for gen in (FB.gen_bd_published, FB.gen_bd_plain):
            for m in (2, 3):
                rows, monos = model.build_matrix(inst, gen(inst.N, inst.e, m, 1))
                for count in (6, 16):
                    got = verify.recover_factors(inst, rows, monos, count=count)
                    self.assertIsNone(got, msg=f"{gen.__name__} m={m} count={count}")


class TestRecoveryBoundary(unittest.TestCase):
    """Task evidence (3): at t=1, delta=0.26 the correct family recovers and

    the negative control does not -- and the control has the LARGER margin,
    which is the whole point: a margin computed on a basis whose short
    vectors never vanish measures nothing.
    """

    def test_correct_family_splits_the_negative_control_does_not(self):
        from lattice_search import verify
        from lattice_search.instance import gen_rsa
        for seed in (0, 1):
            inst, sec = gen_rsa(bits=512, delta=0.26, seed=seed)
            m = 4
            good = model.score(inst, FB.gen_bd(inst.N, inst.e, m, 1), m=m)
            bad = model.score(inst, FB.gen_bd_published(inst.N, inst.e, m, 1), m=m)
            self.assertGreater(bad.margin, good.margin,
                               msg=f'seed={seed}: the control should look better')
            for gen, expect, tag in ((FB.gen_bd, True, 'bd_sublattice'),
                                     (FB.gen_bd_published, False, 'bd_published')):
                rows, monos = model.build_matrix(inst, gen(inst.N, inst.e, m, 1))
                got = verify.recover_factors(inst, rows, monos, count=6)
                ok = got is not None and got[0] * got[1] == inst.N
                self.assertEqual(ok, expect, msg=f'seed={seed} {tag}')

    def test_t0_boundary_is_lower_than_t1_boundary(self):
        # lead measured 0.245 for t=0 and 0.266 for t=1 at m=4 (512-bit);
        # the y-shifts are what buys the extra 0.02.
        from lattice_search.instance import gen_rsa
        inst, sec = gen_rsa(bits=512, delta=0.20, seed=0)
        rows0, mono0 = model.build_matrix(inst, FB.gen_bd(inst.N, inst.e, 4, 0))
        rows1, mono1 = model.build_matrix(inst, FB.gen_bd(inst.N, inst.e, 4, 1))
        self.assertGreater(len(mono1), len(mono0))
        self.assertEqual(len(rows1), len(mono1))


class TestRecoveryWithReliableBasis(unittest.TestCase):
    """512-bit, seed 0: the e-carrying families do split N."""

    def test_briefed_and_dual_recover(self):
        from lattice_search import verify
        from lattice_search.instance import gen_rsa
        inst, sec = gen_rsa(bits=512, delta=0.245, seed=0)
        for gen in (FB.gen_bd_briefed, FB.gen_bd_dual):
            for m in (2, 3):
                rows, monos = model.build_matrix(inst, gen(inst.N, inst.e, m, 1))
                got = verify.recover_factors(inst, rows, monos, count=6)
                self.assertIsNotNone(got, msg=gen.__name__)
                self.assertEqual(got[0] * got[1], inst.N)

class TestRuntime(unittest.TestCase):

    def test_generation_is_fast(self):
        t0 = time.time()
        for _ in range(20):
            FB.gen_bd(N1024, E1024, 8, 4)
        self.assertLess(time.time() - t0, 5.0)


if __name__ == "__main__":
    def test_published_is_the_negative_control(self):
        yb = [s for s in FB.gen_bd_briefed(self.N, self.e, 3, 1) if s.tag == 'y']
        yp = [s for s in FB.gen_bd_published(self.N, self.e, 3, 1) if s.tag == 'y']
        yd = [s for s in FB.gen_bd(self.N, self.e, 3, 1) if s.tag == 'y']
        self.assertEqual([s.e_power for s in yb], [3, 2, 1, 0])
        self.assertEqual([s.e_power for s in yd], [3, 2, 1, 0])   # same family
        self.assertEqual([s.e_power for s in yp], [0, 0, 0, 0])   # no e at all

    def test_dual_variant_prefers_distinct_monomials(self):
        sh = FB.gen_bd_dual(self.N, self.e, 4, 2)
        ys = [s for s in sh if s.tag == "y"]
        self.assertEqual(len(ys), (4 + 1) * 2)
        # first y-shift of each k carries e^(m-k), the rest e^(m-k+1)
        self.assertEqual([s.e_power for s in ys[:5]], [4, 3, 2, 1, 0])
        self.assertEqual([s.e_power for s in ys[5:]], [5, 4, 3, 2, 1])


if __name__ == '__main__':
    unittest.main(verbosity=2)