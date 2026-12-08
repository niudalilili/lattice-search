"""Tests for lattice_search.family_trim -- can BD's sub-lattice trim do anything?

    python -m unittest tests.test_family_trim

Answer, measured: no.  Trimming the top lanes of the x-shifts (the only
knob BD 1999 could have turned) leaves fewer rows than monomials for every
s < 1, i.e. the trimmed table is not a lattice basis at all.  512-bit,
seed 0, m in {3,4}, t=1:

    delta     s=1.00  s=0.95  s=0.90  s=0.80  s=0.70  s=0.60
    0.240      Y       Y       S       S       S       S
    0.265      .       .       S       S       S       S
    0.267      Y (m=4) Y       S       S       S       S
    0.270      .       .       S       S       S       S

    Y = factor recovered, . = not recovered, S = rows < cols (not a basis)

The boundary is the untrimmed one (0.267 for m=4 / t=1); no s moves it,
because every s < 0.95 cannot even be built.  The structural reason lives
in the module docstring of family_trim; it is also asserted here.
"""
import os
import sys
import unittest
from math import log2

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import family_bd as FB                       # noqa: E402
from lattice_search import family_trim as T                      # noqa: E402
from lattice_search import shift, verify                          # noqa: E402
from lattice_search.model import build_matrix                     # noqa: E402


def test_instance(delta=0.25, bits=512, seed=0):
    from lattice_search.instance import gen_rsa
    return gen_rsa(bits=bits, delta=delta, seed=seed)


class TestRegistered(unittest.TestCase):
    def test_family_is_registered_for_the_runner(self):
        self.assertIn("bd_trim", shift.FAMILIES)
        sh = shift.generate("bd_trim", 2 ** 40 + 27, 2 ** 41 + 21, m=2, t=1, s=1.0)
        self.assertEqual(len(sh), FB.bd_dim(2, 1))

    def test_s1_is_exactly_the_bd_family(self):
        for m, t in ((2, 1), (3, 1), (4, 2)):
            a = T.gen(2 ** 40 + 27, 2 ** 41 + 21, m, t, 1.0)
            b = FB.gen_bd(2 ** 40 + 27, 2 ** 41 + 21, m, t)
            self.assertEqual([(s.poly, s.e_power, s.tag) for s in a],
                             [(s.poly, s.e_power, s.tag) for s in b], msg=f"m={m} t={t}")


class TestSquareness(unittest.TestCase):
    """rows == cols is the gate every other number depends on."""

    def setUp(self):
        self.inst, self.sec = test_instance()

    def test_untrimmed_is_square(self):
        for m, t in ((2, 1), (3, 1), (4, 1), (4, 2)):
            sh = T.gen(self.inst.N, self.inst.e, m, t, 1.0)
            ok, rows, cols = T.is_square(sh, self.inst.N, self.inst.e,
                                        self.inst.X, self.inst.Y)
            self.assertTrue(ok, msg=f"m={m} t={t}: {rows}x{cols}")
            self.assertEqual(rows, FB.bd_dim(m, t))

    def test_every_real_trim_is_wide(self):
        # S: rows < cols -- the trimmed table is not a basis.  This is the
        # headline result of the task, so it is asserted, not narrated.
        for m, t in ((3, 1), (4, 1), (5, 1)):
            for s in (0.9, 0.8, 0.7, 0.6, 0.5):
                sh = T.gen(self.inst.N, self.inst.e, m, t, s)
                ok, rows, cols = T.is_square(sh, self.inst.N, self.inst.e,
                                            self.inst.X, self.inst.Y)
                self.assertFalse(ok, msg=f"m={m} t={t} s={s}")
                self.assertLess(rows, cols, msg=f"m={m} t={t} s={s}")

    def test_no_single_row_drop_can_be_balanced(self):
        # every lane is still reached by a higher row -> dropping one row
        # never frees a column
        for m in (2, 3, 4, 5):
            flags = T.drops_are_impossible(m, 0)
            self.assertTrue(all(f or K == m for K, f in flags), msg=str(flags))


class TestEpowerAtTheRoot(unittest.TestCase):
    """Requirement 2: every kept row must still be a multiple of e^m."""

    @staticmethod
    def _eval(pol, x, y):
        return sum(c * x ** i * y ** j for (i, j), c in pol.items())

    def test_all_rows_vanish_mod_e_m_at_the_true_root(self):
        inst, sec = test_instance()
        k, y0 = sec.k, sec.y0
        m, t = 4, 1
        for s in (1.0, 0.95):
            for sh in T.gen(inst.N, inst.e, m, t, s):
                val = self._eval(sh.poly, k, y0) * pow(inst.e, sh.e_power)
                self.assertEqual(val % pow(inst.e, m), 0,
                                 msg=f"s={s} tag={sh.tag} e_power={sh.e_power}")


class TestBoundary(unittest.TestCase):
    """Requirement 3: the delta boundary does not move with s."""

    def _recover(self, delta, m, t, s):
        from lattice_search.instance import gen_rsa
        inst, sec = gen_rsa(bits=512, delta=delta, seed=0)
        sh = T.gen(inst.N, inst.e, m, t, s)
        rows, monos = build_matrix(inst, sh)
        if len(rows) != len(monos):
            return "S"                      # not a basis
        got = verify.recover_factors(inst, rows, monos, count=6)
        return "Y" if got is not None and got[0] * got[1] == inst.N else "."

    def test_boundary_table(self):
        # 512-bit, seed 0 -- the whole trim sweep, millisecond-scale.
        rows = []
        for delta in (0.24, 0.265, 0.267, 0.27):
            got = [self._recover(delta, 4, 1, s) for s in (1.0, 0.95, 0.9, 0.6)]
            rows.append((delta, got))
        print("")
        print("  [trim] 512-bit, m=4, t=1: s = 1.0 / 0.95 / 0.9 / 0.6")
        for delta, got in rows:
            print(f"    delta={delta}: " + " ".join(got))
        status = dict(rows)
        # untrimmed recovers up to the known boundary and not past it
        self.assertEqual(status[0.24][0], "Y")
        self.assertEqual(status[0.267][0], "Y")
        self.assertEqual(status[0.27][0], ".")
        # every real trim is unusable (S) at every delta
        for delta, got in rows:
            self.assertEqual(set(got[2:]), {"S"}, msg=f"delta={delta}: {got}")

    def test_trim_never_beats_the_untrimmed_family(self):
        for delta in (0.245, 0.26):
            base = self._recover(delta, 4, 1, 1.0)
            for s in (0.9, 0.75, 0.6):
                self.assertEqual(self._recover(delta, 4, 1, s), "S")
            self.assertIn(base, ("Y", "."))


if __name__ == "__main__":
    unittest.main(verbosity=2)

