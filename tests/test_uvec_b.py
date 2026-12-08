"""Tests for lattice_search.family_uvec_b -- BD in the (u, x, y) basis.

    python -m unittest tests.test_uvec_b

The layout: x-shifts u^k x^i e^(m-k) (k = 0..m, 0 <= i <= m-k), y-shifts
u^k y^j e^(m-k) (j = 1..t, k = floor(m/t)*j..m), columns keyed by what a
monomial carries in the independent (u, x, y) base.  Everything below is
computed, not quoted: the module is pure arithmetic, so this suite is fast
and needs no LLL.
"""
import os
import sys
import unittest
from math import isqrt, log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_uvec_b as U                      # noqa: E402
from lattice_search import family_bd as FB, poly as P              # noqa: E402
from lattice_search.model import Instance, Shift, build_matrix      # noqa: E402

N512 = 2 ** 512 - 569
E512 = 2 ** 512 - 159


class TestLayout(unittest.TestCase):
    def test_sublattice_rows_match_the_reference_scripts(self):
        # for kk in range(floor(mm/tt)*jj, mm + 1)
        for m, t in ((4, 1), (4, 2), (6, 3)):
            got = U.sublattice_rows(m, t)
            want = [(j, list(range((m // t) * j, m + 1))) for j in range(1, t + 1)]
            self.assertEqual(got, want, msg=f"m={m} t={t}")

    def test_t_eq_1_keeps_only_the_top_y_row(self):
        # floor(m/1)*1 = m: with t = 1 the y-shifts collapse to k = m,
        # so the (u,x,y) lattice is SMALLER than the (x,y) family.
        for m in (2, 3, 4):
            self.assertEqual(U.sublattice_rows(m, 1), [(1, [m])])
            self.assertLess(U.dim_uvec(m, 1), FB.bd_dim(m, 1))

    def test_square_and_triangular(self):
        for m in range(1, 8):
            for t in range(1, m + 1):
                ok, rows, cols = U.is_square(m, t)
                self.assertTrue(ok, msg=f"m={m} t={t}: {rows} rows {cols} cols")
                self.assertTrue(U.is_triangular(m, t), msg=f"m={m} t={t}")
                self.assertEqual(rows, U.dim_uvec(m, t))

    def test_t_gt_1_is_bigger_not_smaller(self):
        self.assertGreater(U.dim_uvec(6, 2), U.dim_uvec(6, 1))
        self.assertGreater(U.dim_uvec(6, 3), U.dim_uvec(6, 2))


class TestDeterminantRate(unittest.TestCase):
    """Where does this pivot map put the boundary?  (Target: 1 - 1/sqrt(2).)"""

    def rate(self, delta, m=6, t=1):
        return U.rate(1024.0, 1024.0, delta, m, t)

    def test_rate_is_above_half_and_does_not_reach_0289(self):
        # boundary = delta where the rate is ~0; it sits ABOVE 1/2 here
        for m, t in ((4, 1), (6, 1), (6, 2)):
            r = U.rate(1024.0, 1024.0, 0.5, m, t)
            self.assertGreater(r, 0.0, msg=f"m={m} t={t}")
        # at the target delta the rate is still far from zero
        self.assertGreater(self.rate(0.2929), 0.17)

    def test_no_t_reaches_the_target_delta(self):
        # the pivot-map boundary is NEGATIVE for every t (rate > 0 always),
        # i.e. the founding-mode reading of this layout has no boundary at
        # all -- far from converging to 1 - 1/sqrt(2).
        for m, t in ((4, 1), (6, 1), (6, 3), (8, 2)):
            r0 = U.rate(1024.0, 1024.0, 0.0, m, t)
            r1 = U.rate(1024.0, 1024.0, 1.0, m, t)
            delta0 = -r0 / (r1 - r0)
            self.assertLess(delta0, 0.0, msg=f"m={m} t={t}")

    def test_projected_rows_dominate(self):
        # how much of the lattice is NOT expressible as (u-1)^k x^i
        for m, t in ((4, 1), (6, 1), (8, 2)):
            nf, _sf, np_, _sp = U.founding_mode(m, t)
            self.assertGreater(np_, 0.6 * U.dim_uvec(m, t), msg=f"m={m} t={t}")

class TestExpansionIntoTheXYModel(unittest.TestCase):
    """What happens when u = 1 + x*y is substituted back (the (x,y) model)."""

    @staticmethod
    def _shifts_xy(m, t):
        T = {(0, 0): 1, (1, 1): 1}
        out = []
        for k in range(m + 1):
            for i in range(m - k + 1):
                out.append(Shift(P.mul_mono(P.pow(T, k), i, 0), m - k, "x"))
        for j, ks in U.sublattice_rows(m, t):
            for k in ks:
                out.append(Shift(P.mul_mono(P.pow(T, k), 0, j), m - k, "y"))
        return out

    def test_expanding_u_makes_it_wide(self):
        inst = Instance(N=N512, e=E512, delta=0.26, X=1 << 130,
                        Y=4 * isqrt(N512) + 1)
        for m, t in ((3, 1), (4, 1), (5, 2)):
            rows, monos = build_matrix(inst, self._shifts_xy(m, t))
            self.assertLess(len(rows), len(monos), msg=f"m={m} t={t}")
            self.assertEqual(len(rows), U.dim_uvec(m, t))

    def test_the_extra_columns_are_the_pure_y_ladder(self):
        # expanding (1+xy)^k x^i / (1+xy)^k y^j adds the columns y, xy^2, ...
        # which no pivot uses: exactly the "wide" failure the (u,x,y) base
        # avoids by never expanding.
        inst = Instance(N=N512, e=E512, delta=0.26, X=1 << 130,
                        Y=4 * isqrt(N512) + 1)
        m, t = 4, 1
        rows, monos = build_matrix(inst, self._shifts_xy(m, t))
        piv = [(i + k, k) for k in range(m + 1) for i in range(m - k + 1)]
        piv += [(k, j + k) for j, ks in U.sublattice_rows(m, t) for k in ks]
        extra = sorted(set(monos) - set(piv))
        self.assertTrue(extra)
        self.assertTrue(all(b > 0 and a < b for a, b in extra), msg=str(extra))


class TestContract(unittest.TestCase):
    def test_cannot_be_built_is_explicit(self):
        self.assertIsInstance(U.cannot_be_built, str)
        self.assertIn("three-variable", U.cannot_be_built)


class TestTriangularity(unittest.TestCase):
    """Q2: is the pivot block triangular?  Yes -- but not diagonal.

    Building it needs the u -> 1 + xy substitution, i.e. the (x,y) model,
    where u^k x^i y^j becomes x^(k+i) y^(k+j) rather than ((u-1)^k x^i y^j).
    So the rank of the expanded block is checked, never its determinant:
    there is no well-defined diagonal to multiply.
    """

    @staticmethod
    def _expanded(m, t):
        T = {(0, 0): 1, (1, 1): 1}
        out = []
        for k in range(m + 1):
            for i in range(m - k + 1):
                out.append(("x", k, i, 0, Shift(P.mul_mono(P.pow(T, k), i, 0), m - k, "x")))
        for j, ks in U.sublattice_rows(m, t):
            for k in ks:
                out.append(("y", k, 0, j, Shift(P.mul_mono(P.pow(T, k), 0, j), m - k, "y")))
        return out

    def test_rank_equals_row_count(self):
        from flint import fmpz_mat
        inst = Instance(N=N512, e=E512, delta=0.26, X=1 << 130, Y=4 * isqrt(N512) + 1)
        for m, t in ((2, 1), (3, 1), (4, 1), (4, 2), (5, 2)):
            R = self._expanded(m, t)
            rows, _monos = build_matrix(inst, [r[4] for r in R])
            self.assertEqual(fmpz_mat(rows).rank(), len(rows), msg=f"m={m} t={t}")
            self.assertEqual(len(rows), U.dim_uvec(m, t))

    def test_no_row_reaches_above_its_pivot(self):
        for m, t in ((3, 1), (4, 1), (4, 2)):
            for tag, k, i, j, sh in self._expanded(m, t):
                piv = (k + i, k) if tag == "x" else (k, j + k)
                for (a, b) in sh.poly:
                    self.assertLessEqual(a + b, piv[0] + piv[1], f"m={m} t={t}")


if __name__ == "__main__":
    unittest.main(verbosity=2)

