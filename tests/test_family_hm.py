"""Tests for lattice_search.family_hm -- the Herrmann-May unravelled family.

    python -m unittest tests.test_family_hm

Two claims are checked here, and only these two:
  (a) ALGEBRA: every row (f*T)^k x^i y^j e^(m-k) is a multiple of e^m at the
      true root (k0, p+q), so the HH precondition holds row by row;
  (b) SHAPE: the family is NOT square, for any (m, t) tested -- triangle
      rows < cols, rectangle rows >= cols but rank deficient -- so there is
      no determinant and therefore no delta_max to report.  The delta_max
      entry of this family in the experiments log is "not measured, and
      why", not a number.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_bd as FB                        # noqa: E402
from lattice_search import family_hm as H                          # noqa: E402
from lattice_search import poly as P, shift                        # noqa: E402
from lattice_search.bound import rsa_key_poly                      # noqa: E402
from lattice_search.model import build_matrix                       # noqa: E402

N512 = 2 ** 512 - 569
E512 = 2 ** 512 - 159


def inst(delta=0.26, bits=512, seed=0):
    from lattice_search.instance import gen_rsa
    return gen_rsa(bits=bits, delta=delta, seed=seed)


class TestAlgebra(unittest.TestCase):
    """(a) every row is a multiple of e^m at the true root."""

    @staticmethod
    def _eval(pol, x, y):
        return sum(c * x ** i * y ** j for (i, j), c in pol.items())

    def test_all_rows_vanish_mod_e_m(self):
        i_, sec = inst()
        k0, y0 = sec.k, sec.y0
        for m in (2, 3, 4):
            for s in H.gen(i_.N, i_.e, m):
                val = self._eval(s.poly, k0, y0) * pow(i_.e, s.e_power)
                self.assertEqual(val % pow(i_.e, m), 0,
                                 msg=f"m={m} tag={s.tag} e_power={s.e_power}")

    def test_f_times_t_is_the_unravelled_polynomial(self):
        # f*T = (1 + x(N+1-y)) * (1 + xy) = 1 + x(N+1-y) + xy + x^2 y (N+1-y)
        N = 1000003
        f = rsa_key_poly(N)
        T = {(0, 0): 1, (0, 1): 1}
        got = P.mul(f, T)
        self.assertEqual(got.get((0, 0)), 1)
        self.assertEqual(got.get((1, 0)), N + 1)   # from f
        self.assertEqual(got.get((1, 1)), N + 1 - 1)  # -y from f plus x*u


class TestShape(unittest.TestCase):
    """(b) it is not a basis: no determinant, no bound."""

    def test_shape_table(self):
        # MEASURED with T = 1 + u, u the third coordinate:
        #   m : rows / cols / rank      (512-bit)
        #   2 : 10 / 12 / 10
        #   3 : 20 / 22 / 19
        #   4 : 35 / 35 / 31   <- square in count, rank deficient
        #   5 : 56 / 51 / 46
        #   6 : 84 / 70 / 64
        # so the family is not a basis for any m: either wide or singular.
        from flint import fmpz_mat
        i_, _s = inst()
        want = {2: (10, 12, 10), 3: (20, 22, 19), 4: (35, 35, 31), 5: (56, 51, 46)}
        for m, (r0, c0, rk0) in want.items():
            rows, monos = build_matrix(i_, H.gen(i_.N, i_.e, m))
            self.assertEqual(len(rows), r0, msg=f"m={m}")
            self.assertEqual(len(monos), c0, msg=f"m={m}")
            rank = fmpz_mat(rows).rank()
            self.assertEqual(rank, rk0, msg=f"m={m}")
            self.assertTrue(len(rows) != len(monos) or rank < len(rows), msg=f"m={m}")

    def test_rectangle_is_square_but_rank_deficient(self):
        from flint import fmpz_mat
        i_, _s = inst()
        for m in (3, 4):
            rows, monos = build_matrix(i_, H.gen_rectangle(i_.N, i_.e, m))
            self.assertEqual(len(rows), sum((m - k + 1) ** 2 for k in range(m + 1)))
            self.assertLess(fmpz_mat(rows).rank(), len(rows), msg=f"m={m}")

    def test_t_does_not_change_the_row_set(self):
        # the unravelled family replaces BD y-shifts, it does not add to them
        for m in (2, 3):
            a = H.gen(N512, E512, m, t=0)
            b = H.gen(N512, E512, m, t=3)
            self.assertEqual([(s.poly, s.e_power) for s in a],
                             [(s.poly, s.e_power) for s in b])

    def test_registered_under_unravelled(self):
        self.assertIn("unravelled", shift.FAMILIES)
        self.assertEqual(len(shift.generate("unravelled", N512, E512, m=2)), 10)

    def test_row_set_differs_from_bd(self):
        # BD: rows x^i f^k (x-shifts) + y^j f^k (y-shifts), family_bd.gen_bd
        # HM: rows (fT)^k x^i y^j over a triangle -- every HM row with j > 0
        #     or i+j>0 is absent from the BD set, so the sets are not equal
        m = 2
        bd = FB.gen_bd(N512, E512, m, 1)
        hm = H.gen(N512, E512, m)
        key = lambda s: tuple(sorted(s.poly.items()))
        self.assertNotEqual({key(s) for s in bd}, {key(s) for s in hm})


class TestNoBound(unittest.TestCase):
    def test_no_delta_max_can_be_reported(self):
        # the honest record: a non-basis has no determinant, hence no bound
        i_, _s = inst()
        rows, monos = build_matrix(i_, H.gen(i_.N, i_.e, 3))
        self.assertNotEqual(len(rows), len(monos))
        from lattice_search import lattice
        with self.assertRaises(ValueError):
            lattice.log2_abs_det(rows)


if __name__ == "__main__":
    unittest.main(verbosity=2)

