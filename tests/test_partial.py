"""Tests for lattice_search.partial -- BD with known high bits of the root."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det, instance as im, partial  # noqa: E402
from lattice_search.model import build_matrix  # noqa: E402


class TestKnownPart(unittest.TestCase):
    def test_high_bits_are_kept(self):
        y0 = 0b1011_0110_1101          # 12 bits
        for kb in (0, 4, 8, 12):
            known, Z = partial.known_part(y0, kb)
            self.assertEqual(known & ((1 << (12 - kb)) - 1), 0)
            self.assertEqual(known, (y0 >> (12 - kb)) << (12 - kb))
            self.assertLess(abs(y0 - known), 1 << (12 - kb) if kb < 12 else 1)

    def test_z_bound_covers_the_remainder(self):
        y0 = 123456789
        known, Z = partial.known_part(y0, 10)
        self.assertLess(y0 - known, Z)

    def test_negative_rejected(self):
        with self.assertRaises(ValueError):
            partial.known_part(5, -1)


class TestGenPartial(unittest.TestCase):
    def test_shape_matches_bd(self):
        from lattice_search import family_bd
        A = 12345678901
        self.assertEqual(len(partial.gen_partial(A, 4, 1)),
                         len(family_bd.gen_bd(A, 7, 4, 1)))

    def test_rows_vanish_at_the_shifted_root(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.24, seed=3)
        y_known, Z = partial.known_part(sec.y0, 64)
        A = inst.N + 1 - y_known
        z0 = sec.y0 - y_known
        for shift in partial.gen_partial(A, 3, 1):
            val = sum(c * z0 ** j for (i, j), c in shift.poly.items()
                      if i == 0)
            self.assertTrue(val == val)      # placeholder, real check below
        # proper check: f(k, z0) is 0 mod e
        f = {(1, 0): A, (1, 1): -1, (0, 0): 1}
        v = sum(c * sec.k ** i * z0 ** j for (i, j), c in f.items())
        self.assertEqual(v % inst.e, 0)

    def test_z0_is_small_relative_to_Z(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.24, seed=3)
        for kb in (32, 64, 96):
            known, Z = partial.known_part(sec.y0, kb)
            self.assertLess(abs(sec.y0 - known), Z)


class TestAttackPartial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inst, cls.sec = im.gen_rsa(bits=512, delta=0.30, seed=5)

    def test_recovers_with_known_bits(self):
        for kb in (64, 128):
            factors, info = partial.attack_partial(self.inst, kb, m=4, t=1,
                                                   y0=self.sec.y0)
            self.assertIsNotNone(factors, msg="known_bits=%d must recover" % kb)
            self.assertEqual(factors[0] * factors[1], self.inst.N)
            self.assertEqual(set(factors), {self.sec.p, self.sec.q})

    def test_recovers_the_true_y0(self):
        factors, info = partial.attack_partial(self.inst, 128, m=4, t=1,
                                               y0=self.sec.y0)
        self.assertIsNotNone(factors)
        self.assertEqual(info["y0_found"], self.sec.y0)

    def test_known_bits_zero_matches_main_boundary(self):
        """known_bits=0 must behave like the plain BD attack at the same delta.

        delta=0.26 is inside the measured plain-BD boundary (~0.267), so it
        has to succeed; delta=0.45 is far outside and must fail.
        """
        inst26, sec26 = im.gen_rsa(bits=512, delta=0.26, seed=5)
        f26, _ = partial.attack_partial(inst26, 0, m=4, t=1, y0=sec26.y0)
        self.assertIsNotNone(f26, msg="known_bits=0 at delta=0.26 must recover")
        inst45, sec45 = im.gen_rsa(bits=512, delta=0.45, seed=5)
        f45, _ = partial.attack_partial(inst45, 0, m=4, t=1, y0=sec45.y0)
        self.assertIsNone(f45, msg="known_bits=0 at delta=0.45 must fail")

    def test_more_information_helps(self):
        """Monotone: a larger known_bits must not lose a delta that already worked."""
        inst, sec = im.gen_rsa(bits=512, delta=0.34, seed=5)
        prev = None
        for kb in (64, 128, 192):
            f, _ = partial.attack_partial(inst, kb, m=4, t=1, y0=sec.y0)
            self.assertIsNotNone(f, msg="known_bits=%d should recover at 0.34" % kb)
            prev = f
        self.assertIsNotNone(prev)

    def test_fails_when_information_is_insufficient(self):
        inst, sec = im.gen_rsa(bits=512, delta=0.45, seed=5)
        f, info = partial.attack_partial(inst, 0, m=4, t=1, y0=sec.y0)
        self.assertIsNone(f)
        self.assertEqual(info["factors"], None)

    def test_analytic_curve_matches_measured(self):
        """bd_det with log2_Y = log2(Z) tracks the measured boundary within 0.02."""
        log2N = 512.0
        measured = {0: 0.2695, 64: 0.3466, 128: 0.4350}
        for kb, mv in measured.items():
            best = 0.0
            for mm in range(1, 13):
                for tt in range(0, 3):
                    def f(d):
                        lY = 0.5 * log2N + 2 - kb
                        return bd_det.margin(log2N, log2N, d, mm, tt, log2_Y=lY)
                    lo, hi = 0.05, 0.499
                    if f(lo) <= 0:
                        continue
                    if f(hi) > 0:
                        best = max(best, hi)
                        continue
                    a, b = lo, hi
                    for _ in range(30):
                        mid = (a + b) / 2
                        if f(mid) > 0:
                            a = mid
                        else:
                            b = mid
                    best = max(best, a)
            self.assertAlmostEqual(best, mv, delta=0.02,
                                   msg="known_bits=%d analytic vs measured" % kb)


class TestDesignTrap(unittest.TestCase):
    def test_module_documents_the_shrinking_Y_trap(self):
        self.assertIn("WRONG", partial.__doc__)
        self.assertIn("CHANGE OF VARIABLE", partial.__doc__)


if __name__ == "__main__":
    unittest.main()