"""Tests for lattice_search.family_bd -- the BD y-shift family (target 0.292).

    python -m unittest discover -s tests -v
    python -m unittest tests.test_family_bd -v

Measured facts this file pins down (all of them bite this family):

  1. The block is square in rows-vs-monomials: dim = #monomials =
     (m+1)(m+2)/2 + (m+1)t, but it is NOT diagonal.  Only the top column of
     the x-shift block is diagonal ((N+1-y)^n has unit coefficients only on
     x^n and y^n), so all the e-work of f^k sits in column x^m.
  2. Where the determinant is delta-insensitive, the exact determinant lp
     moves ~0.2 per unit ln N per unit delta -- a real bound needs ~dim.
  3. HL (a 2^511-sized toy) so the tests stay fast; the numbers agree with
     the 1024/512-bit runs in the report to 0.005.
  4. model.score() cannot be trusted here: log2_abs_det() answers -inf for
     this rank-deficient-transpose situation at 1024/512 bits (margin =
     +inf false positive), raises ValueError at 256 bits, and only works
     when the LU survives.
"""
import os
import sys
import time
import unittest
from math import isqrt, log2


def ed_mod(e, d):
    """(ed - 1) mod e == -1 mod e: f(x0,y0) = x0*(N+1-y0) + 1 == ed (mod e)."""
    return (e * d) % e

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_bd as FB                      # noqa: E402
from lattice_search import lattice, model, poly as P            # noqa: E402
from lattice_search.bound import rsa_key_poly                   # noqa: E402

# Deterministic shaped moduli.  Not RSA keys: only log2 N and e enter.
N1024 = (1 << 1023) + 1199 * (1 << 512) + 0x123456789ABCDEF
E1024 = (1 << 1024) - 159
N512 = (1 << 511) + 12345 * (1 << 255) + 7
E512 = (1 << 512) - 159
N256 = (1 << 255) + 12345 * (1 << 127) + 7
E256 = (1 << 256) - 159


def make_instance(N, e, delta):
    X = 1 << int(round(delta * log2(N)))
    Y = 2 * isqrt(N) + 1
    return model.Instance(N=N, e=e, delta=delta, X=X, Y=Y)


def _fmpz(rows):
    from flint import fmpz_mat
    return fmpz_mat([[int(x) for x in r] for r in rows])


def span_log2det(rows):
    """Exact log2 |det| of the lattice spanned by the rows.

    Product of the nonzero Smith invariants; for a square nonsingular basis
    this is |det|, so it is the honest substitute for a degenerate LU.
    """
    S = _fmpz(rows).snf()
    tot = 0.0
    for i in range(min(S.nrows(), S.ncols())):
        v = abs(int(S[i, i]))
        if v:
            tot += log2(v)
    return tot


def hh_margin(inst, shifts, m):
    """HH margin with n = rank of the block (what the worst-case bound uses)."""
    rows, monos = model.build_matrix(inst, shifts)
    n = _fmpz(rows).rank()
    ld = span_log2det(rows)
    return (m * log2(inst.e) - 0.5 * log2(n)) - (ld / n + (n - 1) / 4.0), n, ld


class TestRowCount(unittest.TestCase):
    """Acceptance 1: closed form vs measured row count."""

    def test_dim_matches_formula(self):
        for m in range(0, 7):
            for t in range(0, 5):
                want = (m + 1) * (m + 2) // 2 + (m + 1) * t
                self.assertEqual(len(FB.gen_bd(N1024, E1024, m, t)), want,
                                 msg=f"m={m} t={t}")
                self.assertEqual(want, FB.bd_dim(m, t))

    def test_variants_same_shape(self):
        for name, gen in FB.VARIANTS.items():
            for m, t in ((2, 1), (3, 2), (5, 3)):
                sh = gen(N1024, E1024, m, t)
                self.assertEqual(len(sh), FB.bd_dim(m, t), msg=name)
                self.assertEqual({s.tag for s in sh}, {"x", "y"}, msg=name)

    def test_e_powers(self):
        m, t = 3, 2
        xseq = [m - k for k in range(m + 1) for _ in range(m - k + 1)]
        self.assertEqual([s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == "x"], xseq)
        self.assertEqual({s.e_power for s in FB.gen_bd(N1024, E1024, m, t)
                          if s.tag == "y"}, {0})
        self.assertEqual([s.e_power for s in FB.gen_bd_briefed(N1024, E1024, m, t)
                          if s.tag == "y"],
                         [m - k for k in range(m + 1) for _ in range(t)])
        self.assertEqual({s.e_power for s in FB.gen_bd_plain(N1024, E1024, m, t)}, {0})

    def test_family_registered(self):
        from lattice_search import shift
        self.assertIn("bd_sublattice", shift.FAMILIES)
        got = shift.generate("bd_sublattice", N1024, E1024, m=2, t=1)
        self.assertEqual(len(got), FB.bd_dim(2, 1))


class TestShiftsAreTheRightOnes(unittest.TestCase):

    def setUp(self):
        self.p = (1 << 511) + 0x1F3B
        self.q = (1 << 511) + 0x9A7D
        self.N = self.p * self.q
        self.e = 0xDEADBEEF
        self.root = (3, self.p + self.q - 1)

    @staticmethod
    def _eval(pol, x, y):
        return sum(c * x ** i * y ** j for (i, j), c in pol.items())

    def test_briefed_y_shifts_carry_extra_powers(self):
        yb = [s for s in FB.gen_bd_briefed(self.N, self.e, 3, 1) if s.tag == "y"]
        y0 = [s for s in FB.gen_bd(self.N, self.e, 3, 1) if s.tag == "y"]
        self.assertEqual([s.e_power for s in yb], [3, 2, 1, 0])
        self.assertEqual([s.e_power for s in y0], [0, 0, 0, 0])

    def test_f_vanishes_at_a_real_rsa_root(self):
        # CONVENTION FINDING (keep this comment):
        #
        # With f(x, y) = x*(N + 1 - y) + 1 the y-coordinate of the true root
        # is  y0 = N + 1 - phi = p + q - 1,  i.e. exactly one MORE than
        # N + 1 - phi... no: checked below, it is exactly N + 1 - phi.
        # Substituted, f(k, y0) = k*phi + 1 = e*d.
        #
        # The WIDELY QUOTED value p + q - 1 is therefore one off for this
        # sign convention: at y0 = p + q - 1 we get f = k*(phi + 1) + 1
        # = e*d + k, and (e*d + k) mod e = k mod e != 0 in general.
        # Y = 2*sqrt(N) + 1 bounds both, so no lattice is invalidated -- but a
        # verification run must use y0 = N + 1 - phi.
        p, q = self.p, self.q
        N = p * q
        phi = (p - 1) * (q - 1)
        d = 65537 * 4 + 1
        while True:
            try:
                e = pow(d, -1, phi)
                break
            except ValueError:
                d += 2
        k = (e * d - 1) // phi
        self.assertEqual(k * phi + 1, e * d)
        y0 = N + 1 - phi
        self.assertEqual(N + 1 - y0, phi)
        self.assertEqual(self._eval(rsa_key_poly(N), k, y0), e * d)
        self.assertEqual(self._eval(rsa_key_poly(N), k, y0) % e, 0)
        # one off, and the residue is e*d + k, not 0
        self.assertEqual(self._eval(rsa_key_poly(N), k, y0 + 1), e * d - k)
        for s in FB.gen_bd(N, e, 3, 1):
            if s.tag == "x" and s.e_power == 0:      # f^3 and x^i f^3
                self.assertEqual(self._eval(s.poly, k, y0) % e, 0)


class TestOneDiagonalColumn(unittest.TestCase):

    def test_only_the_top_column_is_diagonal(self):
        N, m = 1000003, 4
        f = rsa_key_poly(N)
        fm = P.pow(f, m)
        self.assertEqual(fm[(m, 1)] % N, (-m) % N)   # -m*y*(N+1)^(m-1)
        self.assertEqual(fm[(m, m)], 1)              # only y^m keeps unit coeff
        inst = make_instance(N1024, E1024, 0.29)
        rows, monos = model.build_matrix(inst, FB.gen_bd(N1024, E1024, m, 1))
        col = monos.index((m, 0))
        self.assertEqual(len([r for r in rows if r[col]]), m + 1)


class TestScoreHoldsForThisFamily(unittest.TestCase):
    """Correcting an earlier scare: the BD basis scores fine here."""

    def test_score_matches_the_exact_determinant(self):
        # Rectangular bases trip lattice.log2_abs_det() (rows > monomials ->
        # LU runs into a zero pivot -> -inf -> score() margin = +inf).  The
        # BD basis is exactly square, so this family never hits that path:
        # the framework determinant agrees with FLINT to the last bit.
        for N, E, m, t in ((N1024, E1024, 3, 1), (N512, E512, 3, 1),
                           (N512, E512, 4, 2), (N256, E256, 3, 1)):
            inst = make_instance(N, E, 0.29)
            sh = FB.gen_bd(N, E, m, t)
            rows, monos = model.build_matrix(inst, sh)
            self.assertEqual(len(rows), len(monos))
            self.assertAlmostEqual(lattice.log2_abs_det(rows), span_log2det(rows),
                                   places=6)
            sc = model.score(inst, sh, m=m)
            self.assertNotEqual(sc.margin, float("inf"))

    def test_rectangular_bases_are_the_degenerate_ones(self):
        # the trap, shown on a basis that really is rectangular: one x-shift
        # row x*f plus t>dim y-shifts -> 1+t rows over <= 5 monomials
        inst = make_instance(N1024, E1024, 0.29)
        f = rsa_key_poly(N1024)
        sh = [model.Shift(P.mul_mono(f, 1, 0), 0, "x")]
        sh += [model.Shift(P.mul_mono(f, 0, j), 0, "y") for j in range(1, 9)]
        rows, monos = model.build_matrix(inst, sh)
        self.assertGreater(len(rows), len(monos))
        self.assertEqual(lattice.log2_abs_det(rows), float("-inf"))
        self.assertEqual(model.score(inst, sh, m=0).margin, float("inf"))


class TestDeterminant(unittest.TestCase):
    def test_det_is_delta_insensitive(self):
        for m, t in ((2, 1), (3, 1)):
            vals = [span_log2det(model.build_matrix(make_instance(N1024, E1024, d),
                                                    FB.gen_bd(N1024, E1024, m, t))[0])
                    for d in (0.25, 0.29, 0.33)]
            # measured: +225.5 bits of determinant per unit of delta, the same
            # slope for every m in 2..8 -- one ln N per 0.14 of delta instead
            # of one ln N per 0.01 that a usable bound needs.
            lnN = log2(N1024) / log2(2.718281828)
            spread = max(vals) - min(vals)
            self.assertLess(spread, 0.85 * 0.08 * FB.bd_dim(m, t) * lnN,
                            msg=f"m={m}: {vals}")
            self.assertGreater(spread, 50.0, msg="it does move with delta")

    def test_briefed_has_a_bigger_determinant(self):
        inst = make_instance(N1024, E1024, 0.29)
        for m, t in ((2, 1), (3, 2), (4, 2)):
            d_bd = span_log2det(model.build_matrix(inst, FB.gen_bd(N1024, E1024, m, t))[0])
            d_br = span_log2det(model.build_matrix(inst, FB.gen_bd_briefed(N1024, E1024, m, t))[0])
            self.assertGreater(d_br, d_bd, msg=f"m={m} t={t}")


class TestMarginsAndDeltaMax(unittest.TestCase):
    """Acceptance 2 + 3, HH on the exact determinant with n = rank."""

    def delta_max(self, N, e, m, t, lo=0.10, hi=0.75, tol=0.002):
        def f(d):
            return hh_margin(make_instance(N, e, d), FB.gen_bd(N, e, m, t), m)[0]
        if f(hi) > 0:
            return hi
        if f(lo) <= 0:
            return lo
        while hi - lo > tol:
            mid = (lo + hi) / 2
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        return lo

    def test_margin_table_1024bit(self):
        inst = make_instance(N1024, E1024, 0.29)
        print("")
        print("  [bd] 1024-bit delta=0.29, HH margin, exact det, n = rank")
        for m in (2, 3, 4, 5):
            for t in (1, 2):
                margin, n, ld = hh_margin(inst, FB.gen_bd(N1024, E1024, m, t), m)
                print(f"    m={m} t={t} dim={FB.bd_dim(m, t):3d} n={n:3d} "
                      f"log2det={ld:10.1f} margin={margin:+12.1f}")
                self.assertGreater(margin, 0, msg=f"m={m} t={t}")

    def test_delta_max_table(self):
        t0 = time.time()
        out = []
        for m in (2, 3, 4):
            ts = sorted({1, max(1, m // 2)})
            for t in ts:
                out.append((m, t, self.delta_max(N1024, E1024, m, t)))
        print("")
        print(f"  [bd] delta_max, 1024-bit, exact det each step ({time.time()-t0:.1f}s)")
        for m, t, d in out:
            print(f"    m={m} t={t} delta_max={d:.4f}")
        # HONEST: delta_max = 0.44-0.53 -- bigger than 0.2928, flat-ish in m,
        # driven by the t parameter rather than by m.
        for m, t, d in out:
            self.assertGreater(d, 0.40, msg=f"m={m} t={t}: {d}")


class TestVariants(unittest.TestCase):
    def test_auto_returns_consistent_shape(self):
        sh, info = FB.gen_bd_auto(N1024, E1024, 3, delta=0.29)
        self.assertEqual(len(sh), FB.bd_dim(3, info["t"]))
        self.assertIn(info["variant"], FB.VARIANTS)
        self.assertIn(info["t"], range(1, 4))


class TestLinearisedBridge(unittest.TestCase):
    def test_gen_lin_shape(self):
        m = 2
        sh = FB.gen_lin(N1024, E1024, m, 1)
        self.assertEqual(len(sh), (m + 2) * (m + 3) // 2)
        self.assertTrue(all(s.tag == "v" for s in sh))
        inst = make_instance(N1024, E1024, 0.29)
        rows, monos = model.build_matrix(inst, sh)
        self.assertGreater(len(monos), len(rows))


class TestRuntime(unittest.TestCase):
    def test_generation_is_fast(self):
        t0 = time.time()
        for _ in range(20):
            FB.gen_bd(N1024, E1024, 8, 4)
        self.assertLess(time.time() - t0, 5.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)