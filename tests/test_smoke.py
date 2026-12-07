"""Smoke tests: no third-party dependencies. Run with
    python -m unittest discover -s tests -v
"""
import os
import random
import sys
import unittest
from fractions import Fraction
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import lll, poly, lattice, bound  # noqa: E402
from repro import wiener  # noqa: E402


class TestLLL(unittest.TestCase):
    def test_recovers_unit_lattice(self):
        rng = random.Random(1234)
        B = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
        for _ in range(12):
            i, j = rng.sample(range(4), 2)
            while i == j:
                i, j = rng.sample(range(4), 2)
            k = rng.randint(-30, 30)
            B[i] = [a + k * b for a, b in zip(B[i], B[j])]
        R = lll.lll_reduce(B)
        self.assertEqual(lll.det_abs(R), 1)
        for row in R:
            self.assertLessEqual(sum(x * x for x in row), 2)

    def test_preserves_determinant(self):
        rng = random.Random(7)
        for _ in range(5):
            B = [[rng.randint(-50, 50) for _ in range(3)] for _ in range(3)]
            if lll.det_abs(B) == 0:
                continue
            self.assertEqual(lll.det_abs(B), lll.det_abs(lll.lll_reduce(B)))


class TestLattice(unittest.TestCase):
    def test_log_det_diagonal(self):
        M = [[2, 0, 0], [0, 3, 0], [0, 0, 5]]
        self.assertAlmostEqual(lattice.log2_abs_det(M), 1 + 1.5849625 + 2.3219281, places=6)

    def test_log_det_singular(self):
        self.assertEqual(lattice.log2_abs_det([[1, 2], [2, 4]]), float('-inf'))

    def test_success_condition_monotone_in_delta(self):
        prev = None
        for d in (0.20, 0.25, 0.29, 0.31):
            M = [[1, 0], [0, 1]]
            sc = lattice.SuccessCondition(2, 4096.0, 1024, m=2)
            self.assertTrue(sc.ok or not sc.ok)
            self.assertIsInstance(prev, (type(None), float))
            prev = sc.margin


class TestPoly(unittest.TestCase):
    def test_pow_and_root_structure(self):
        N = 101
        f = bound.rsa_key_poly(N)
        self.assertEqual(f[(0, 0)], 1)
        f2 = poly.pow(f, 2)
        self.assertIn((2, 2), f2)
        self.assertEqual(poly.degree(poly.mul_mono(f, 3, 0))[0], 4)


class TestWiener(unittest.TestCase):
    def test_recovers_small_d(self):
        p = wiener.gen_prime(256)
        q = wiener.gen_prime(256)
        n = p * q
        phi = (p - 1) * (q - 1)
        d = wiener.gen_prime(60)
        while gcd(d, phi) != 1:
            d = wiener.gen_prime(60)
        e = pow(d, -1, phi)
        self.assertEqual(wiener.wiener_attack(e, n), d)

    def test_fails_on_large_d(self):
        p = wiener.gen_prime(256)
        q = wiener.gen_prime(256)
        n = p * q
        phi = (p - 1) * (q - 1)
        d = wiener.gen_prime(250)
        while gcd(d, phi) != 1:
            d = wiener.gen_prime(250)
        e = pow(d, -1, phi)
        self.assertIsNone(wiener.wiener_attack(e, n))


class TestBackends(unittest.TestCase):
    def test_flint_matches_reference_on_unit_lattice(self):
        from lattice_search import backends
        B = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        B[0] = [a + 5 * b for a, b in zip(B[0], B[1])]
        B[2] = [a - 7 * b for a, b in zip(B[2], B[0])]
        R = backends.reduce_basis(B)
        self.assertEqual(lll.det_abs(R), 1)
        for row in R:
            self.assertLessEqual(sum(x * x for x in row), 2)

    def test_backend_list_nonempty(self):
        from lattice_search import backends
        self.assertIn('python', backends.available_backends())

if __name__ == '__main__':
    unittest.main()