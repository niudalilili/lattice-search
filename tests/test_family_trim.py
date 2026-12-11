"""Trimmed families are valid rectangular lattices; improvement is open.

The old tests asserted that rows < cols made a trimmed table "not a basis".
That claim is withdrawn. These tests only pin algebra, shape and the error that
must NOT recur (calling a rectangular full-row-rank table illegal).
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_bd as FB, family_trim as T  # noqa: E402
from lattice_search import instance as im, lattice, model, shift  # noqa: E402


class TestRegistered(unittest.TestCase):
    def test_family_is_registered(self):
        self.assertIn('bd_trim', shift.FAMILIES)
        sh = shift.generate('bd_trim', 2 ** 40 + 27, 2 ** 41 + 21,
                            m=2, t=1, s=1.0)
        self.assertEqual(len(sh), FB.bd_dim(2, 1))

    def test_s1_is_exactly_the_custom_family(self):
        for m, t in ((2, 1), (3, 1), (4, 2)):
            a = T.gen(2 ** 40 + 27, 2 ** 41 + 21, m, t, 1.0)
            b = FB.gen_bd(2 ** 40 + 27, 2 ** 41 + 21, m, t)
            self.assertEqual([(s.poly, s.e_power, s.tag) for s in a],
                             [(s.poly, s.e_power, s.tag) for s in b])


class TestShapeAndRank(unittest.TestCase):
    def setUp(self):
        self.inst, self.sec = im.gen_rsa(bits=512, delta=0.25, seed=0)

    def test_untrimmed_is_square(self):
        for m, t in ((2, 1), (3, 1), (4, 1), (4, 2)):
            sh = T.gen(self.inst.N, self.inst.e, m, t, 1.0)
            rows, monos = model.build_matrix(self.inst, sh)
            info = lattice.analyze_basis(rows)
            self.assertEqual(info.kind, 'square_full')
            self.assertEqual((info.rows, info.cols), (FB.bd_dim(m, t),) * 2)

    def test_real_trims_are_valid_rectangular_bases(self):
        # 4 rows / 12..20 columns, all independent in the measured range.
        for s in (0.9, 0.8, 0.7, 0.6, 0.5):
            sh = T.gen(self.inst.N, self.inst.e, 4, 1, s)
            rows, monos = model.build_matrix(self.inst, sh)
            info = lattice.analyze_basis(rows)
            self.assertEqual(info.kind, 'rect_full_row_rank', msg=f's={s}')
            self.assertEqual(info.rank, info.rows)
            self.assertEqual(info.det_kind, 'gram')

    def test_rectangular_trim_can_be_scored(self):
        sh = T.gen(self.inst.N, self.inst.e, 4, 1, 0.6)
        sc = model.score_basis(self.inst, sh, m=4)
        self.assertEqual(sc.det_kind, 'gram')
        self.assertEqual(sc.dim, sc.rows)

    def test_trim_rows_still_vanish_mod_e_m(self):
        for s in (1.0, 0.9, 0.6):
            for sh in T.gen(self.inst.N, self.inst.e, 4, 1, s):
                val = sum(c * self.sec.k ** i * self.sec.y0 ** j
                          for (i, j), c in sh.poly.items())
                self.assertEqual(
                    (val * self.inst.e ** sh.e_power) % self.inst.e ** 4, 0)

    def test_old_drops_helper_is_only_lane_coverage(self):
        flags = T.drops_are_impossible(4, 0)
        self.assertTrue(all(flag or K == 4 for K, flag in flags))
        self.assertIn('proves nothing', T.drops_are_impossible.__doc__)


if __name__ == '__main__':
    unittest.main()
