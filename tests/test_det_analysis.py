"""G1 tests for det_analysis: analytic det vs numeric det.

Run with  python -m unittest discover -s tests -v

The purpose of these tests is gate G1 (docs/施工文档.md section 7): a hand-derived
det(L) must be checked against the determinant of the matrix the code actually
builds, automatically. Four groups:

  * triangular families (diagonal, upper/lower triangular, block diagonal) -> agree;
  * non-triangular families -> compare_det *reports* the disagreement, it does not
    quietly produce a number (this is what G1 is for);
  * a real BD rectangle family from model/instance -> end-to-end demonstration;
  * the gate itself is not a rubber stamp (perturb one coefficient, break an
    e_power, change X -> G1 must fail).

Known limitation of lattice.log2_abs_det, pinned by
test_numeric_reference_breaks_at_256_bits: its LL test is abs(piv) < 1e-300 on a
float that already carries the product of the previous ~m exponents, so from
roughly 10k-bit determinants it raises ValueError("math domain error") on
well-conditioned lattices -- a normal RSA m=3 instance reproduces it. det_analysis
does not depend on that path: it keeps an exact integer reference
(flint_exact_log2_det, with a pure-python Bareiss fallback here) and reports
"numeric unavailable" rather than a nan. lattice.py is not modified by this task.
"""
import math
import os
import random
import sys
import time
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import det_analysis as det  # noqa: E402
from lattice_search import lattice  # noqa: E402
from lattice_search import poly  # noqa: E402
from lattice_search.instance import gen_rsa  # noqa: E402
from lattice_search.model import Instance, Shift, build_matrix  # noqa: E402


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def toy_instance(N=10007 * 10009, e=65537, X=41, Y=20020):
    """Hand-sized instance: X, Y, e small, every determinant exactly computable."""
    return Instance(N=N, e=e, delta=0.25, X=X, Y=Y)


def exact_det_bareiss(M):
    """Exact integer determinant (fraction-free Bareiss): the reference of last resort."""
    n = len(M)
    if n == 0:
        return 1
    a = [list(row) for row in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            for r in range(k + 1, n):
                if a[r][k]:
                    a[k], a[r] = a[r], a[k]
                    sign = -sign
                    break
            else:
                return 0
        akk = a[k][k]
        ak = a[k]
        for i in range(k + 1, n):
            ai = a[i]
            aik = ai[k]
            for j in range(k + 1, n):
                ai[j] = (ai[j] * akk - aik * ak[j]) // prev
        prev = akk
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1]


def exact_log2_det(M):
    """log2 |det| from an exact determinant (FLINT when present, else Bareiss)."""
    try:
        return det.flint_exact_log2_det(M)
    except ImportError:
        d = exact_det_bareiss(M)
        return float("-inf") if d == 0 else math.log2(abs(d))


def numeric_log2_det(M):
    """lattice.log2_abs_det; ValueError (its LL test firing) becomes 'unavailable'."""
    try:
        return lattice.log2_abs_det(M)
    except ValueError:
        return float("nan")


def rel_err(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1.0)


def diagonal_family():
    """Square diagonal: row i is the monomial x^i, coefficient i+1, e^i mod 3."""
    return [Shift({(i, 0): i + 1}, e_power=i % 3) for i in range(5)]


def lower_family(n, rng=None, j=0, e_power=None, max_x=4):
    """Row r supported on x^0..x^r (times y^j): lower triangular in x-major lex.

    Each row is one x-list only, total degree <= max_x. The BD polynomials reach
    total degree 2m+1, so real families rarely qualify -- that difference *is* what
    makes this family triangular; it keeps the synthetic cases honest.
    """
    rng = rng or random.Random(0)
    shifts = []
    for r in range(n):
        p = {(r, j): rng.randint(1, 9)}
        for c in range(r):
            p[(c, j)] = rng.randint(-6, 6) or 1
        shifts.append(Shift(p, (r % 2) if e_power is None else e_power))
    return shifts


def upper_family(n, rng=None, j=0, max_x=4):
    """Row r supported on x^r..x^(max_x-1): mirror image of lower_family."""
    rng = rng or random.Random(0)
    shifts = []
    for r in range(n):
        p = {(r, j): rng.randint(1, 9)}
        for c in range(r + 1, max_x):
            p[(c, j)] = rng.randint(-6, 6) or 1
        shifts.append(Shift(p, 0))
    return shifts


def bd_rectangle(inst, m=3, t=1):
    """BD rectangle family (notes/papers/bd1999.md section 3) -- the real thing.

    x-shifts  g_{i,k} = x^i f^k e^(m-k),   k = 0..m,  i = 0..m-k
    y-shifts  h_{j,k} = y^j f^k e^(m-k),   k = 0..m,  j = 1..t
    with f(x, y) = x(N + 1 - y) + 1, root (k, p + q - 1) mod e.
    """
    f = {(1, 0): inst.N + 1, (1, 1): -1, (0, 0): 1}
    shifts = []
    for k in range(m + 1):
        fk = poly.pow(f, k)
        for i in range(m - k + 1):
            shifts.append(Shift(poly.mul_mono(fk, i, 0), m - k, "x"))
    for k in range(m + 1):
        fk = poly.pow(f, k)
        for j in range(1, t + 1):
            shifts.append(Shift(poly.mul_mono(fk, 0, j), m - k, "y"))
    return shifts


# The non-triangular test family: row r is supported on x^r and x^(r+2), so each
# row reaches twice as far as the previous one and, in lex, no row owns a sole
# pivot column. {0: 1, 1: -1} *does* pick a pivot chain through it, and the
# diagonal product along that chain is not the determinant -- exactly the silent
# error G1 exists to catch:
#
#   det  = 1*3 - 1*2 = 1                (log2 0.0)
#   fake = (1*X^2) * (3*X^3) = 3*X^5    (log2 26.79 for X = 41)
CROSSED = [Shift({(0, 0): 1, (2, 0): 1}), Shift({(1, 0): 2, (3, 0): 3})]


# ---------------------------------------------------------------------------
# 1. triangular structure detection
# ---------------------------------------------------------------------------

class TestTriangularStructure(unittest.TestCase):
    def test_diagonal_family(self):
        tri = det.triangular_structure(diagonal_family(), "xy")
        self.assertIsNotNone(tri)
        self.assertEqual([r for r, _ in tri], [0, 1, 2, 3, 4])
        self.assertEqual([mono for _, mono in tri], [(i, 0) for i in range(5)])

    def test_lower_triangular(self):
        tri = det.triangular_structure(lower_family(7, random.Random(11)), "xy")
        self.assertIsNotNone(tri)
        self.assertEqual([m for _, m in tri], [(i, 0) for i in range(7)])

    def test_upper_triangular_has_no_diagonal_in_x_lex(self):
        """Each row reaches past every later row: no row owns a sole pivot column."""
        shifts = upper_family(4, random.Random(3))
        for order in (("x", "y"), ("y", "x"), {0: 1, 1: 0}, {0: -1, 1: 0}):
            self.assertIsNone(det.triangular_structure(shifts, order), order)

    def test_upper_triangular_becomes_lower_when_rows_are_reversed(self):
        """Triangularity depends on the row order: reversed, the same matrix works."""
        shifts = upper_family(5, random.Random(3))
        tri = det.triangular_structure(list(reversed(shifts)), "xy")
        self.assertIsNotNone(tri)
        self.assertEqual([m for _, m in tri], [(i, 0) for i in range(5)])

    def test_dependent_rows_are_rejected(self):
        dep = [Shift({(0, 0): 1, (1, 0): 1}), Shift({(0, 0): 2, (1, 0): 2})]
        self.assertIsNone(det.triangular_structure(dep, "xy"))
        self.assertTrue(math.isnan(det.log2_det_analytic(toy_instance(), dep)))

    def test_zero_column_is_rejected(self):
        shifts = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
        self.assertIsNone(det.triangular_structure(shifts, "xy"))

    def test_order_dependence_is_real(self):
        """Crossed supports: never diagonal, but {0:1,1:-1} does give a pivot chain."""
        self.assertIsNone(det.triangular_structure(CROSSED, "xy"))
        tri = det.triangular_structure(CROSSED, {0: 1, 1: -1})
        self.assertIsNotNone(tri)
        self.assertEqual([m for _, m in tri], [(3, 0), (2, 0)])

    def test_bad_order_raises_but_a_bad_family_never_does(self):
        for bad in ("xx", "zz", []):
            with self.assertRaises(ValueError):
                det.triangular_structure(diagonal_family(), bad)
        self.assertIsNone(det.triangular_structure(CROSSED, "xy"))

    def test_empty_family(self):
        self.assertEqual(det.triangular_structure([], "xy"), [])
        self.assertEqual(det.log2_det_analytic(toy_instance(), []), 0.0)


# ---------------------------------------------------------------------------
# 2. analytic det == numeric det on triangular families
# ---------------------------------------------------------------------------

class TestAnalyticMatchesNumeric(unittest.TestCase):
    def assertAgrees(self, inst, shifts, order=None, tol=1e-12):
        rep = det.g1_report(inst, shifts, tol=tol, order=order)
        self.assertTrue(math.isfinite(rep["analytic"]), rep)
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertLess(rep["rel"], 1e-12, rep)
        return rep

    def test_diagonal_matrix(self):
        inst = toy_instance()
        rep = self.assertAgrees(inst, diagonal_family(), order="xy")
        expected = sum(math.log2(i + 1) + i * math.log2(inst.X)
                       + (i % 3) * math.log2(inst.e) for i in range(5))
        self.assertAlmostEqual(rep["analytic"], expected, places=9)
        exact = exact_log2_det(build_matrix(inst, diagonal_family())[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_lower_triangular_random(self):
        inst = toy_instance()
        for seed in (0, 1, 2):
            shifts = lower_family(6, random.Random(seed))
            rep = self.assertAgrees(inst, shifts, order="xy")
            exact = exact_log2_det(build_matrix(inst, shifts)[0])
            self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_upper_triangular_rows_reversed(self):
        inst = toy_instance()
        shifts = list(reversed(upper_family(6, random.Random(21))))
        rep = self.assertAgrees(inst, shifts, order="xy")
        exact = exact_log2_det(build_matrix(inst, shifts)[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_block_diagonal(self):
        """Two triangular blocks on disjoint y: det is the product of both."""
        inst = toy_instance()
        shifts = lower_family(3, random.Random(9), j=0) + lower_family(3, random.Random(9), j=1, e_power=1)
        tri = det.triangular_structure(shifts, "xy")
        self.assertIsNotNone(tri)
        rep = self.assertAgrees(inst, shifts, order="xy")
        exact = exact_log2_det(build_matrix(inst, shifts)[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_analytic_equals_exact_integer_det(self):
        """Strongest form available at toy scale: int == int, exactly."""
        inst = toy_instance()
        shifts = lower_family(5, random.Random(4))
        self.assertEqual(det.det_analytic(inst, shifts, order="xy"),
                         exact_det_bareiss(build_matrix(inst, shifts)[0]))

    def test_negative_determinant_uses_absolute_value(self):
        inst = toy_instance()
        rng = random.Random(8)
        shifts = []
        for r in range(4):
            p = {(r, 0): -rng.randint(1, 9)}
            for c in range(r):
                p[(c, 0)] = rng.randint(-4, 4) or 1
            shifts.append(Shift(p, 0))
        M = build_matrix(inst, shifts)[0]
        self.assertLess(exact_det_bareiss(M), 0, "want a negative determinant here")
        rep = self.assertAgrees(inst, shifts, order="xy")
        self.assertLess(rel_err(rep["analytic"], math.log2(abs(exact_det_bareiss(M)))), 1e-12)

    def test_huge_determinant_stays_in_log2(self):
        """e^m alone is ~2^10240: a float would overflow, a log2 sum must not."""
        inst = Instance(N=2 ** 512 - 1, e=2 ** 1024 - 1, delta=0.3, X=1 << 300, Y=1 << 512)
        shifts = [Shift({(1, 0): 3}, e_power=10), Shift({(0, 1): 5}, e_power=9)]
        rep = det.g1_report(inst, shifts)
        expected = (math.log2(3) + math.log2(inst.X) + 10 * math.log2(inst.e)
                    + math.log2(5) + math.log2(inst.Y) + 9 * math.log2(inst.e))
        self.assertAlmostEqual(rep["analytic"], expected, places=6)
        self.assertGreater(rep["analytic"], 9000)
        self.assertEqual(rep["status"], "PASS", rep)


# ---------------------------------------------------------------------------
# 3. non-triangular families: G1 must REPORT the disagreement
# ---------------------------------------------------------------------------

class TestNonTriangularIsReported(unittest.TestCase):
    def test_crossed_supports_are_not_triangular(self):
        inst = toy_instance()
        self.assertIsNone(det.triangular_structure(CROSSED, "xy"))
        analytic, numeric, diff = det.compare_det(inst, CROSSED, order="xy")
        self.assertTrue(math.isnan(analytic))
        self.assertIsNone(diff)          # nan must not leak out as a number
        self.assertTrue(math.isfinite(numeric))
        self.assertFalse(det.gate_g1(inst, CROSSED, order="xy"))
        rep = det.g1_report(inst, CROSSED, order="xy")
        self.assertEqual(rep["status"], "NOT-TRIANGULAR")
        self.assertFalse(rep["triangular"])

    def test_a_forced_triangularisation_is_caught_by_the_mismatch(self):
        """The whole point: a triangular-looking family whose det is not the product."""
        inst = toy_instance()
        tri = det.triangular_structure(CROSSED, {0: 1, 1: -1})
        self.assertIsNotNone(tri)
        rep = det.g1_report(inst, CROSSED, order={0: 1, 1: -1})
        self.assertEqual(rep["status"], "MISMATCH")
        self.assertGreater(abs(rep["diff"]), 100.0)
        M = build_matrix(inst, CROSSED)[0]
        exact = math.log2(abs(exact_det_bareiss(M)))
        self.assertLess(rel_err(rep["numeric"], exact), 1e-12)   # numeric is right
        self.assertGreater(abs(rep["analytic"] - exact), 100.0)  # analytic is not

    def test_default_order_never_turns_a_mismatch_into_a_pass(self):
        inst = toy_instance()
        self.assertFalse(det.gate_g1(inst, CROSSED))
        rep = det.g1_report(inst, CROSSED)
        self.assertIn(rep["status"], ("MISMATCH", "NOT-TRIANGULAR"))

    def test_require_g1_raises_with_a_reason(self):
        inst = toy_instance()
        with self.assertRaises(AssertionError) as ctx:
            det.require_g1(inst, CROSSED, order="xy")
        self.assertIn("G1 not applicable", str(ctx.exception))
        dep = [Shift({(0, 0): 1, (1, 0): 1}), Shift({(0, 0): 2, (1, 0): 2})]
        with self.assertRaises(det.G1EmbeddedNonTriangular):
            det.require_g1(inst, dep)
        self.assertIsInstance(det.require_g1(inst, lower_family(4)), dict)


# ---------------------------------------------------------------------------
# 4. end-to-end: a real BD rectangle family (m=3, t=1)
# ---------------------------------------------------------------------------

class TestBDRectangleEndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.instance, cls.secret = gen_rsa(bits=128, delta=0.28, seed=7)
        cls.shifts = bd_rectangle(cls.instance, m=3, t=1)

    def test_dimension_matches_the_paper(self):
        m, t = 3, 1
        self.assertEqual(len(self.shifts), (m + 1) * (m + 2) // 2 + (m + 1) * t)
        self.assertEqual(len(self.shifts), 14)
        rows, monos = build_matrix(self.instance, self.shifts)
        self.assertEqual((len(rows), len(monos)), (14, 14))

    def test_family_is_triangular_only_under_the_diagonal_order(self):
        for order in ("xy", "yx", {0: 1, 1: 0}, {0: 0, 1: 1}, {0: -1, 1: 0}):
            self.assertIsNone(det.triangular_structure(self.shifts, order), order)
        tri = det.triangular_structure(self.shifts, {0: 1, 1: -1})
        self.assertIsNotNone(tri)
        self.assertEqual(sorted(r for r, _ in tri), list(range(14)))
        pivots = [mono for _, mono in tri]
        self.assertEqual(len(set(pivots)), 14)

    def test_analytic_matches_exact_determinant(self):
        rows, _ = build_matrix(self.instance, self.shifts)
        analytic = det.log2_det_analytic(self.instance, self.shifts)
        exact = exact_log2_det(rows)
        self.assertLess(rel_err(analytic, exact), 1e-12, (analytic, exact))
        self.assertGreater(exact, 5000)          # ~2^5495: a genuinely huge determinant

    def test_analytic_matches_flint_exact(self):
        try:
            import flint  # noqa: F401
        except ImportError:
            self.skipTest("python-flint not installed")
        rows, _ = build_matrix(self.instance, self.shifts)
        exact = det.flint_exact_log2_det(rows)
        analytic = det.log2_det_analytic(self.instance, self.shifts)
        self.assertLess(rel_err(analytic, exact), 1e-12)

    def test_compare_det_returns_the_three_numbers(self):
        rows, _ = build_matrix(self.instance, self.shifts)
        analytic = det.log2_det_analytic(self.instance, self.shifts)
        numeric = numeric_log2_det(rows)
        a2, n2, diff = det.compare_det(self.instance, self.shifts)
        self.assertEqual(a2, analytic)
        self.assertEqual(n2, numeric)
        if math.isfinite(numeric):
            self.assertLess(abs(diff), 1e-9)
        else:
            self.assertIsNone(diff)

    def test_m_2_g1_passes(self):
        rep = det.g1_report(self.instance, bd_rectangle(self.instance, m=2, t=1))
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertEqual(rep["dim"], 9)

    def test_numeric_reference_breaks_at_256_bits(self):
        """Pins the lattice.log2_abs_det limitation so it cannot regress silently.

        A float carry of ~1e-2500 from the previous pivots makes its LL test
        abs(piv) < 1e-300 fire on a non-singular matrix and math.log2(0) raises.
        The analytic side stays correct because its reference is exact.
        """
        inst, _ = gen_rsa(bits=256, delta=0.28, seed=7)
        shifts = bd_rectangle(inst, m=3, t=1)
        rows, _ = build_matrix(inst, shifts)
        with self.assertRaises(ValueError):
            lattice.log2_abs_det(rows)
        exact = exact_log2_det(rows)
        self.assertLess(rel_err(det.log2_det_analytic(inst, shifts), exact), 1e-12)


# ---------------------------------------------------------------------------
# 5. the gate is not a rubber stamp
# ---------------------------------------------------------------------------

class TestGateIsNotRubberStamp(unittest.TestCase):
    def test_a_single_perturbed_coefficient_fails_the_gate(self):
        inst = toy_instance()
        good = lower_family(5, random.Random(2))
        self.assertTrue(det.gate_g1(inst, good, order="xy"))
        p = dict(good[2].poly)
        i, j = next(iter(p))
        p[(i, j)] += 7
        bad = list(good)
        bad[2] = Shift(p, good[2].e_power)
        self.assertFalse(det.gate_g1(inst, bad, order="xy"))

    def test_wrong_e_power_fails_the_gate(self):
        inst = toy_instance()
        good = lower_family(4, random.Random(6))
        bad = [Shift(s.poly, s.e_power + 1) if k == 0 else s for k, s in enumerate(good)]
        rep = det.g1_report(inst, bad, order="xy")
        self.assertEqual(rep["status"], "MISMATCH")
        self.assertAlmostEqual(rep["diff"], -math.log2(inst.e), places=6)

    def test_wrong_X_fails_the_gate(self):
        inst = toy_instance()
        good = lower_family(4, random.Random(6))
        bigger = Instance(N=inst.N, e=inst.e, delta=inst.delta, X=inst.X * 3, Y=inst.Y)
        self.assertTrue(det.gate_g1(inst, good, order="xy"))
        rep = det.g1_report(bigger, good, order="xy")
        self.assertEqual(rep["status"], "MISMATCH")

    def test_report_carries_what_the_experiment_record_needs(self):
        rep = det.g1_report(toy_instance(), lower_family(4), order="xy")
        for key in ("dim", "analytic", "numeric", "diff", "rel", "tol", "triangular", "ok"):
            self.assertIn(key, rep)


# ---------------------------------------------------------------------------
# 6. timing budget
# ---------------------------------------------------------------------------

class TestBudget(unittest.TestCase):
    def test_g1_sweep_is_fast(self):
        """48 families, each with a numeric gate check and an exact determinant."""
        t0 = time.perf_counter()
        inst = toy_instance()
        passes = 0
        for seed in range(48):
            shifts = lower_family(5 + seed % 3, random.Random(seed))
            if det.gate_g1(inst, shifts, order="xy"):
                passes += 1
            analytic = det.log2_det_analytic(inst, shifts, order="xy")
            exact = exact_log2_det(build_matrix(inst, shifts)[0])
            self.assertLess(rel_err(analytic, exact), 1e-12)
        elapsed = time.perf_counter() - t0
        self.assertEqual(passes, 48)
        self.assertLess(elapsed, 10.0, "G1 sweep took %.2f s" % elapsed)


if __name__ == "__main__":
    unittest.main()
