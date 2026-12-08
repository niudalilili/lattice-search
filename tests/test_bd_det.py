"""G1 for bd_det: the closed-form determinant must match FLINT exactly (A6 audit).

The plain margin() defaults use log2X = delta*log2N and log2Y = log2N/2 + 2, which
differ from a concrete Instance by tens of bits. This test pins the *convention-free*
path (from_instance / explicit log2_X, log2_Y), so every E8 phase-diagram point can
be traced back to a FLINT determinant.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import bd_det, family_bd, lattice, model
from lattice_search.instance import gen_rsa


class TestBdDetMatchesFlint(unittest.TestCase):
    def _check(self, bits, delta, m, t, tol=1e-9):
        inst, _ = gen_rsa(bits, delta, seed=4)
        shifts = family_bd.gen_bd(inst.N, inst.e, m, t)
        rows, monos = model.build_matrix(inst, shifts)
        self.assertEqual(len(rows), len(monos), 'family must be square')
        numeric = lattice.log2_abs_det(rows)
        analytic = bd_det.log2_det(inst.log2_N, inst.log2_e, delta, m, t,
                                   log2_X=math_log2(inst.X),
                                   log2_Y=math_log2(inst.Y))
        rel = abs(analytic - numeric) / abs(numeric)
        self.assertLess(rel, tol, f'm={m} t={t}: {analytic} vs {numeric}')

    def test_small_cases(self):
        for m, t in ((2, 1), (3, 1), (3, 2)):
            self._check(256, 0.25, m, t)

    def test_medium_cases(self):
        self._check(256, 0.25, 4, 2)

    def test_from_instance_helper_agrees(self):
        inst, _ = gen_rsa(256, 0.25, seed=4)
        shifts = family_bd.gen_bd(inst.N, inst.e, 3, 1)
        rows, _ = model.build_matrix(inst, shifts)
        numeric = lattice.log2_abs_det(rows)
        w = bd_det.dim(3, 1)
        analytic = bd_det.from_instance(inst, 0.25, 3, 1)
        lhs = bd_det.log2_det(inst.log2_N, inst.log2_e, 0.25, 3, 1,
                              log2_X=math_log2(inst.X),
                              log2_Y=math_log2(inst.Y)) / w + (w - 1) / 4
        self.assertAlmostEqual(analytic, 3 * inst.log2_e - 0.5 * math_log2(w) - lhs,
                               places=6)
        self.assertLess(abs(lhs - (numeric / w + (w - 1) / 4)) / abs(numeric), 1e-9)

    def test_default_convention_is_documented_gap(self):
        """The default (no overrides) must stay within a few hundredths of a percent."""
        inst, _ = gen_rsa(256, 0.25, seed=4)
        shifts = family_bd.gen_bd(inst.N, inst.e, 3, 1)
        rows, _ = model.build_matrix(inst, shifts)
        numeric = lattice.log2_abs_det(rows)
        default = bd_det.log2_det(inst.log2_N, inst.log2_e, 0.25, 3, 1)
        rel = abs(default - numeric) / abs(numeric)
        self.assertLess(rel, 5e-3)
        self.assertGreater(rel, 0.0)


def math_log2(x):
    from math import log2
    return log2(x)


if __name__ == '__main__':
    unittest.main()