"""Tests for lattice_search.family_lin -- the linearisation NEGATIVE result.

The point of these tests is not "does it attack RSA" (it does not beat BD), it
is to pin the exact algebra and the exact measured loss, so the negative result
is auditable rather than folklore.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_lin, instance as im, verify  # noqa: E402
from lattice_search.model import build_matrix  # noqa: E402


def _inst(bits=256, delta=0.2, seed=1):
    return im.gen_rsa(bits=bits, delta=delta, seed=seed)


class TestLinearisationAlgebra(unittest.TestCase):
    """u = x*y - 1 (NOT xy + 1): the off-by-two in the source note."""

    def test_substitution_is_sound(self):
        inst, sec = _inst()
        k, y0 = sec.k, sec.p + sec.q
        u0 = family_lin.u_bound(1, 1) * 0 + (k * y0 - 1)
        # f(k, u0) = k*(N+1) - u0 = k*phi + 1 = e*d == 0 mod e
        self.assertEqual((k * (inst.N + 1) - u0) % inst.e, 0)
        self.assertEqual(k * (inst.N + 1) - u0, inst.e * sec.d)

    def test_xy_plus_one_would_be_wrong(self):
        """The documented u = xy+1 leaves f = x(N+1) - u + 2, which is not linear.

        Concretely: with u = xy+1 the substitution loses the constant 2, so the
        linearised row would NOT vanish mod e. Pin that difference.
        """
        inst, sec = _inst()
        k, y0 = sec.k, sec.p + sec.q
        u_plus = k * y0 + 1
        # f as if u were xy+1:  x(N+1) - u  !=  f
        wrong = k * (inst.N + 1) - u_plus
        right = k * (inst.N + 1) - (k * y0 - 1)
        self.assertNotEqual(wrong, right)
        # The right substitution is exactly 2 larger, which is precisely the
        # constant lost by writing f = x(N+1) - u instead of x(N+1) - u + 2.
        self.assertEqual(right - wrong, 2)
        # And the wrong one does NOT hit the root's residue class.
        self.assertEqual(right % inst.e, 0)
        self.assertNotEqual(wrong % inst.e, 0)

    def test_u_bound_is_x_times_y(self):
        inst, sec = _inst()
        U = family_lin.u_bound(inst.X, inst.Y)
        u0 = sec.k * (sec.p + sec.q) - 1
        self.assertLess(abs(u0), U)
        # and it is far wider than Y alone -- this is the whole problem
        self.assertGreater(U, inst.Y)


class TestShiftSet(unittest.TestCase):
    def test_rows_vanish_mod_e_m(self):
        inst, sec = _inst()
        k, y0 = sec.k, sec.p + sec.q
        for m, t in ((3, 0), (3, 1), (4, 1), (4, 2)):
            shifts = family_lin.gen_lin(inst.N, inst.e, m=m, t=t)
            for s in shifts:
                val = verify.poly_eval(s.poly, k, y0) * (inst.e ** s.e_power)
                self.assertEqual(val % (inst.e ** m), 0,
                                 msg="m=%d t=%d tag=%s" % (m, t, s.tag))

    def test_pivot_count_matches_row_count(self):
        for m in range(0, 6):
            for t in range(0, 4):
                shifts = family_lin.gen_lin(101, 7, m=m, t=t)
                self.assertEqual(len(shifts), family_lin.lin_dim(m, t))

    def test_u_block_is_rank_deficient_over_zxy(self):
        """The u-rows are combinations of the x-rows once u = xy-1 is expanded.

        This is WHY the family cannot be used by simply substituting back: it is
        the sublattice bookkeeping that makes the linearisation meaningful, and
        that step is not implemented here.
        """
        from flint import fmpz_mat
        inst, _ = _inst()
        shifts = family_lin.gen_lin(inst.N, inst.e, m=3, t=1)
        rows, monos = build_matrix(inst, shifts)
        rank = fmpz_mat([[int(x) for x in r] for r in rows]).rank()
        self.assertLess(rank, len(rows),
                        msg="expected a rank-deficient set once u is expanded")


class TestNegativeResult(unittest.TestCase):
    """The measured conclusion: linearisation LOSES against bd_sublattice."""

    def test_linearised_margin_is_worse_than_bd(self):
        import math
        from lattice_search import instance as im2
        inst, _ = im2.gen_rsa(bits=512, delta=0.20, seed=1)
        lN, le = inst.log2_N, inst.log2_e

        def margin(m, t, delta, u):
            lX = delta * lN
            lb = (lX + 0.5 * lN + 2) if u else (0.5 * lN + 2)
            rows = []
            for k in range(m + 1):
                for i in range(m - k + 1):
                    rows.append((i + k, k, m - k))
            for k in range(m + 1):
                for j in range(1, t + 1):
                    rows.append((k, k + j, m - k))
            dim = len(rows)
            ld = sum(a * lX + b * lb + ek * le for a, b, ek in rows)
            return (m * le - 0.5 * math.log2(dim)) - (ld / dim + (dim - 1) / 4.0)

        bd = margin(4, 1, 0.20, u=False)
        lin = margin(4, 1, 0.20, u=True)
        self.assertGreater(bd, 0, msg="bd must be positive at delta=0.2")
        self.assertLess(lin, 0, msg="linearised must be negative at delta=0.2")
        self.assertGreater(bd - lin, 100,
                           msg="the loss should be >100 bits, measured ~179")

    def test_module_documents_the_status(self):
        self.assertIn("does NOT beat", family_lin.__doc__)
        self.assertIn("sublattice", family_lin.__doc__)


if __name__ == "__main__":
    unittest.main()