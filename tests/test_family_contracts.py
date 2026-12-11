"""Contract tests for family names, aliases, metadata and the standard-BD candidate."""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bound, family_bd as FB, instance as im, lattice  # noqa: E402
from lattice_search import model, shift  # noqa: E402


class TestRegistry(unittest.TestCase):
    def test_public_modules_are_loaded(self):
        for name in ('rect', 'custom_all_yshift_e', 'custom_all_yshift_noe',
                     'bd_std_restricted', 'hm_xy_expanded',
                     'hm_legacy_1plusy', 'lin', 'bd_trim'):
            self.assertIn(name, shift.FAMILIES)

    def test_metadata_states_are_explicit(self):
        self.assertEqual(shift.metadata('custom_all_yshift_e')[2], 'experimental')
        self.assertEqual(shift.metadata('custom_all_yshift_noe')[2],
                         'negative-control')
        self.assertEqual(shift.metadata('hm_legacy_1plusy')[2], 'deprecated')
        self.assertEqual(shift.metadata('bd_std_restricted')[2], 'candidate')
        with self.assertRaises(KeyError):
            shift.metadata('not-a-family')

    def test_aliases_point_to_the_same_rows(self):
        inst, _ = im.gen_rsa(bits=256, delta=0.25, seed=1)
        a = shift.generate('bd_sublattice', inst.N, inst.e, m=2, t=1)
        b = shift.generate('custom_all_yshift_e', inst.N, inst.e, m=2, t=1)
        self.assertEqual([(s.poly, s.e_power) for s in a],
                         [(s.poly, s.e_power) for s in b])


class TestStandardBDCandidate(unittest.TestCase):
    def test_restricted_rows_vanish_mod_e_m(self):
        inst, sec = im.gen_rsa(bits=256, delta=0.22, seed=3)
        for m, t in ((2, 1), (3, 2)):
            for s in FB.gen_bd_std_restricted(inst.N, inst.e, m, t):
                val = sum(c * sec.k ** i * sec.y0 ** j
                          for (i, j), c in s.poly.items())
                self.assertEqual((val * inst.e ** s.e_power) % inst.e ** m, 0)

    def test_restricted_family_is_rectangular_but_full_row_rank(self):
        inst, _ = im.gen_rsa(bits=512, delta=0.25, seed=1)
        for m, t, expected in ((2, 1, (7, 9)), (4, 1, (16, 20)),
                               (4, 2, (19, 25))):
            rows, monos = model.build_matrix(
                inst, FB.gen_bd_std_restricted(inst.N, inst.e, m, t))
            info = lattice.analyze_basis(rows)
            self.assertEqual((info.rows, info.cols, info.rank),
                             (expected[0], expected[1], expected[0]))
            self.assertEqual(info.kind, 'rect_full_row_rank')
            self.assertEqual(info.det_kind, 'gram')

    def test_bound_evaluate_theta_is_not_ragged(self):
        # The old implementation gave each row its own monomial list and raised
        # "ragged matrix". All rows must now share one column space.
        cond = bound.evaluate_theta(323, 17, 1, 0, 0.2)
        self.assertEqual(cond.dim, 4)
        self.assertTrue(math.isfinite(cond.margin))


if __name__ == '__main__':
    unittest.main()
