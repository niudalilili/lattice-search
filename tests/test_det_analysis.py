"""G1 tests for det_analysis: analytic det vs numeric det.

Run with  python -m unittest discover -s tests -v

The purpose of these tests is gate G1 (docs/施工文档.md section 7): a hand-derived
det(L) must be checked against the determinant of the matrix the code actually
builds, automatically. Four groups:

  * triangular families (diagonal, lower triangular, block diagonal) -> agree;
  * non-triangular families -> compare_det *reports* it, it does not quietly
    produce a number (this is what G1 is for);
  * a real BD rectangle family built from model/instance -> end-to-end demo;
  * the gate is not a rubber stamp (perturb a coefficient, an e_power, X).

Two facts about the surrounding code that shape these tests:

  * lattice.log2_abs_det now raises ValueError for a non-square matrix (a
    rectangular shift table is not a lattice basis). Every non-triangular example
    here is therefore a SQUARE matrix; compare_det turns the raise into nan.
  * the BD root is y0 = p + q (f(k,p+q) = k*phi+1 = e*d). Only X and Y enter the
    determinant, so the identity is recorded here rather than used.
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
    """Hand-sized instance: X, Y, e small, every determinant computable exactly."""
    return Instance(N=N, e=e, delta=0.25, X=X, Y=Y)


def exact_det(M):
    """Exact integer determinant for the reference comparison."""
    return det.exact_det_bareiss(M)


def exact_log2_det(M):
    """log2 |det| from an exact determinant (FLINT when present)."""
    try:
        return det.flint_exact_log2_det(M)
    except ImportError:
        return lattice.log2_int(exact_det(M))


def rel_err(a, b):
    """relative distance between two log2 magnitudes."""
    return abs(a - b) / max(abs(a), abs(b), 1.0)


def diagonal_family():
    """Square diagonal: row i is monomial x^i, coefficient i+1, e^(i mod 3)."""
    return [Shift({(i, 0): i + 1}, e_power=i % 3) for i in range(5)]


def lower_family(n, rng=None, j=0, e_power=None, width=None):
    """Row r supported on x^0..x^r (times y^j): lower triangular in x-major lex.

    One variable only, so total degree <= n-1. BD polynomials reach total degree
    2m+1 and are not triangular in plain lex; that difference is what makes this
    synthetic family a clean positive control.
    """
    rng = rng or random.Random(0)
    w = n if width is None else width
    shifts = []
    for r in range(n):
        p = {(r, j): rng.randint(1, 9)}
        for c in range(r):
            p[(c, j)] = rng.randint(-6, 6) or 1
        shifts.append(Shift(p, (r % 2) if e_power is None else e_power))
    return shifts


def crossed_family(n=4):
    """Square and non-triangular: row r holds x^r, x^(r+2), x^(n-1) (mod n).

    Every row reaches the same rightmost monomial, so two rows always share a
    leading monomial; no monomial order can give this matrix a diagonal product.
    The n-1 column keeps the determinant nonzero, so the numeric side is a real
    number rather than a degenerate zero.
    """
    out = []
    for r in range(n):
        p = {(r, 0): r + 2}
        p[((r + 2) % n, 0)] = 1
        p[(n - 1, 0)] = r + 3
        out.append(Shift(p, 0))
    return out


def upper_family(n, rng=None, j=0, max_x=None):
    """Row r supported on x^r..x^(max_x-1): mirror image of lower_family."""
    rng = rng or random.Random(0)
    w = n if max_x is None else max_x
    shifts = []
    for r in range(n):
        p = {(r, j): rng.randint(1, 9)}
        for c in range(r + 1, w):
            p[(c, j)] = rng.randint(-6, 6) or 1
        shifts.append(Shift(p, 0))
    return shifts


def bd_rectangle(inst, m=3, t=1):
    """BD rectangle family (notes/papers/bd1999.md section 3).

    x-shifts  g_{i,k} = x^i f^k e^(m-k),   k = 0..m,  i = 0..m-k
    y-shifts  h_{j,k} = y^j f^k e^(m-k),   k = 0..m,  j = 1..t
    with f(x, y) = x(N + 1 - y) + 1, whose root is (k, p + q) modulo e.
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


# ---------------------------------------------------------------------------
# 1. triangular structure detection
# ---------------------------------------------------------------------------

class TestTriangularStructure(unittest.TestCase):
    def test_diagonal_family(self):
        tri = det.triangular_structure(diagonal_family(), "xy")
        self.assertIsNotNone(tri)
        self.assertEqual([r for r, _ in tri], [0, 1, 2, 3, 4])
        self.assertEqual([m for _, m in tri], [(i, 0) for i in range(5)])

    def test_lower_triangular(self):
        tri = det.triangular_structure(lower_family(7, random.Random(11)), "xy")
        self.assertIsNotNone(tri)
        self.assertEqual([m for _, m in tri], [(i, 0) for i in range(7)])

    def test_upper_family_is_triangular_with_distinct_pivots(self):
        """Every row reaches the same rightmost monomial, yet the FIRST nonzeros
        are distinct ((0,0), (1,0), ...), so permuting rows onto the diagonal makes
        the table triangular and |det| is still the diagonal product.

        An earlier version of this test asserted None here, which was wrong: the
        diagonal exists. Genuinely non-triangular families are covered by
        test_crossed_supports_are_never_triangular below.
        """
        for n in (3, 5):
            shifts = upper_family(n, random.Random(3))
            tri = det.triangular_structure(shifts, "xy")
            self.assertIsNotNone(tri)
            self.assertEqual([m for _, m in tri], [(i, 0) for i in range(n)])

    def test_crossed_supports_are_never_triangular(self):
        fam = crossed_family(4)
        for order in det.order_candidates():
            self.assertIsNone(det.triangular_structure(fam, order), order)
        self.assertIsNone(det.triangular_structure(fam))

    def test_dependent_rows_are_rejected(self):
        dep = [Shift({(0, 0): 1, (1, 0): 1, (2, 0): 3}),
               Shift({(0, 0): 2, (1, 0): 2, (2, 0): 3}),
               Shift({(0, 0): 4, (1, 0): 1, (2, 0): 5})]
        self.assertIsNone(det.triangular_structure(dep, "xy"))
        self.assertIsNone(det.det_analytic(toy_instance(), dep))

    def test_square_lower_triangular_is_accepted_even_with_a_empty_column(self):
        """Both rows live on x^1, x^2 (x^0 never appears) and this IS triangular."""
        shifts = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
        tri = det.triangular_structure(shifts)
        self.assertIsNotNone(tri)
        self.assertEqual([m for _, m in tri], [(1, 0), (2, 0)])
        # All rows live on y = 0, so y-major and x-major coincide: the family is
        # triangular in both. (Expecting None here was a test bug, not a property
        # of the family.)
        self.assertEqual(det.triangular_structure(shifts, ("y", "x")), tri)

    def test_rectangular_family_is_not_a_basis(self):
        """2 shifts over x^0..x^3: no determinant at all, and no honest diagonal."""
        shifts = [Shift({(0, 0): 1, (2, 0): 1}), Shift({(1, 0): 2, (3, 0): 3})]
        self.assertIsNone(det.triangular_structure(shifts, "xy"))
        rep = det.g1_report(toy_instance(), shifts)
        self.assertEqual(rep["status"], "NOT-TRIANGULAR")

    def test_bad_order_raises_but_a_bad_family_never_does(self):
        for bad in ("xx", "zz", []):
            with self.assertRaises(ValueError):
                det.triangular_structure(diagonal_family(), bad)
        self.assertIsNone(det.triangular_structure(crossed_family(4), "xy"))

    def test_history_diagnostic_names_the_offending_column(self):
        fam = crossed_family(4)
        diag = det._history_diagnostic(fam)
        self.assertIsNotNone(diag)
        self.assertGreater(len(diag["holders"]), 0)
        self.assertIn("col", diag)
        self.assertIn("reason", diag)
        self.assertIsNone(det._history_diagnostic(lower_family(5), ("x", "y")))
    def test_empty_family(self):
        self.assertEqual(det.triangular_structure([], "xy"), [])
        self.assertEqual(det.det_analytic(toy_instance(), []), 1)
        self.assertEqual(det.log2_det_analytic(toy_instance(), []), 0.0)


# ---------------------------------------------------------------------------
# 2. analytic det == numeric det on triangular families
# ---------------------------------------------------------------------------

class TestAnalyticMatchesNumeric(unittest.TestCase):
    def assertAgrees(self, inst, shifts, order=None, tol=1e-12):
        rep = det.g1_report(inst, shifts, tol=tol, order=order)
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertLess(rep["rel"], 1e-12, rep)
        return rep

    def test_diagonal_matrix(self):
        inst = toy_instance()
        rep = self.assertAgrees(inst, diagonal_family(), order="xy")
        expected = sum(math.log2(i + 1) + i * math.log2(inst.X)
                       + (i % 3) * math.log2(inst.e) for i in range(5))
        self.assertAlmostEqual(rep["analytic"], expected, places=6)
        exact = exact_log2_det(build_matrix(inst, diagonal_family())[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_lower_triangular_random(self):
        inst = toy_instance()
        for seed in (0, 1, 2):
            shifts = lower_family(6, random.Random(seed))
            rep = self.assertAgrees(inst, shifts, order="xy")
            exact = exact_log2_det(build_matrix(inst, shifts)[0])
            self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_upper_triangular_after_reversing_rows(self):
        """Distinct y per column so the rows do own distinct leading monomials."""
        inst = toy_instance()
        rng = random.Random(21)
        shifts = []
        for r in range(4):
            p = {(r, r): rng.randint(1, 9)}
            for c in range(r + 1, 4):
                p[(c, c)] = rng.randint(-6, 6) or 1
            shifts.append(Shift(p, 0))
        # Rows already form a lower-triangular chain (pivots (0,0)..(3,3));
        # reversing the row order must NOT change the determinant, only its sign.
        self.assertIsNotNone(det.triangular_structure(shifts, "xy"))
        flipped = list(reversed(shifts))
        rep = self.assertAgrees(inst, flipped, order="xy")
        exact = exact_log2_det(build_matrix(inst, flipped)[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)
        self.assertAlmostEqual(det.g1_report(inst, shifts, order="xy")["analytic"],
                               rep["analytic"], places=6)

    def test_block_diagonal(self):
        """Two triangular blocks on disjoint y: det is the product of both."""
        inst = toy_instance()
        shifts = (lower_family(3, random.Random(9), j=0)
                  + lower_family(3, random.Random(9), j=1, e_power=1))
        self.assertIsNotNone(det.triangular_structure(shifts, "xy"))
        rep = self.assertAgrees(inst, shifts, order="xy")
        exact = exact_log2_det(build_matrix(inst, shifts)[0])
        self.assertLess(rel_err(rep["analytic"], exact), 1e-12)

    def test_analytic_equals_exact_integer_det(self):
        """Strongest form available at toy scale: int == int, exactly."""
        inst = toy_instance()
        shifts = lower_family(5, random.Random(4))
        self.assertEqual(det.det_analytic(inst, shifts, order="xy"),
                         exact_det(build_matrix(inst, shifts)[0]))

    def test_determinant_sign_is_discarded(self):
        """log2 uses |det|: flipping row signs flips det, not the analytic value."""
        inst = toy_instance()
        good = lower_family(4, random.Random(8))
        self.assertTrue(det.gate_g1(inst, good, order="xy"))
        base = det.log2_det_analytic(inst, good, order="xy")
        signs = [1, 1, 1, -1]
        flipped = []
        for sgn, s in zip(signs, good):
            p = {}
            for mono in s.poly:
                p[mono] = sgn * s.poly[mono]
            flipped.append(Shift(p, s.e_power))
        M = build_matrix(inst, flipped)[0]
        exact = exact_det(M)
        self.assertLess(exact, 0, "want a negative determinant here")
        rep = self.assertAgrees(inst, flipped, order="xy")
        self.assertLess(rel_err(rep["analytic"], math.log2(abs(exact))), 1e-12)
        self.assertAlmostEqual(rep["analytic"], base, places=9)

    def test_huge_determinant_stays_in_log2(self):
        """e^m alone is ~2^10240: a float would overflow, an integer must not."""
        inst = Instance(N=2 ** 512 - 1, e=2 ** 1024 - 1, delta=0.3,
                        X=1 << 300, Y=1 << 512)
        shifts = [Shift({(1, 0): 3}, e_power=10), Shift({(0, 1): 5}, e_power=9)]
        rep = det.g1_report(inst, shifts)
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertGreater(rep["analytic"], 9000)


# ---------------------------------------------------------------------------
# 3. non-triangular families: G1 must REPORT the disagreement
# ---------------------------------------------------------------------------

class TestNonTriangularIsReported(unittest.TestCase):
    def test_crossed_supports_report_not_triangular(self):
        inst = toy_instance()
        analytic, numeric, diff = det.compare_det(inst, crossed_family(4))
        self.assertTrue(math.isnan(analytic))
        self.assertTrue(math.isfinite(numeric))   # the matrix is a real determinant
        self.assertIsNone(diff)            # nan must not leak out as a number
        self.assertFalse(det.gate_g1(inst, crossed_family(4)))
        rep = det.g1_report(inst, crossed_family(4))
        self.assertEqual(rep["status"], "NOT-TRIANGULAR")
        self.assertFalse(rep["triangular"])
        self.assertFalse(rep["ok"])

    def test_the_diagonal_product_would_have_been_wrong(self):
        """Quantify the trap: the fake diagonal is not the determinant."""
        inst = toy_instance()
        fam = crossed_family(4)
        M = build_matrix(inst, fam)[0]
        real = math.log2(abs(exact_det(M)))
        fake = 0.0
        for shift in fam:
            lead = max((i, j) for (i, j) in shift.poly)
            fake += math.log2(abs(shift.poly[lead])) + lead[0] * math.log2(inst.X)
        self.assertGreater(abs(fake - real), 10.0, (fake, real))

    def test_require_g1_raises_with_a_reason(self):
        inst = toy_instance()
        with self.assertRaises(det.G1NotApplicable) as ctx:
            det.require_g1(inst, crossed_family(4))
        self.assertIn("G1 not applicable", str(ctx.exception))
        dep = [Shift({(0, 0): 1, (1, 0): 1}), Shift({(0, 0): 2, (1, 0): 2})]
        with self.assertRaises(det.G1NotApplicable):
            det.require_g1(inst, dep)
        self.assertIsInstance(det.require_g1(inst, lower_family(4)), dict)


# ---------------------------------------------------------------------------
# 4. end-to-end: a real BD rectangle family (m=3, t=1)
# ---------------------------------------------------------------------------

class TestBDRectangleEndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.instance, cls.secret = gen_rsa(bits=256, delta=0.28, seed=7)
        cls.shifts = bd_rectangle(cls.instance, m=3, t=1)

    def test_dimension_matches_the_paper(self):
        m, t = 3, 1
        self.assertEqual(len(self.shifts), (m + 1) * (m + 2) // 2 + (m + 1) * t)
        rows, monos = build_matrix(self.instance, self.shifts)
        self.assertEqual((len(rows), len(monos)), (14, 14))

    def test_root_is_p_plus_q(self):
        """f(k, p+q) = k*phi + 1 = e*d = 0 mod e; f(k, p+q-1) = k mod e."""
        s = self.secret
        e, N = self.instance.e, self.instance.N
        f = lambda x, y: x * (N + 1 - y) + 1
        self.assertEqual(f(s.k, s.p + s.q) % e, 0)
        self.assertEqual(f(s.k, s.p + s.q - 1) % e, s.k % e)
        self.assertEqual(getattr(s, "y0", s.p + s.q), s.p + s.q)

    def test_family_is_triangular_somewhere(self):
        tri = det.triangular_structure(self.shifts)
        self.assertIsNotNone(tri)
        self.assertEqual(len(tri), 14)
        self.assertEqual(sorted(r for r, _ in tri), list(range(14)))
        pivots = [mono for _, mono in tri]
        self.assertEqual(len(set(pivots)), 14)
        self.assertIsNotNone(det.triangular_structure(self.shifts, ("y", "x")))

    def test_analytic_matches_exact_determinant(self):
        rows, _ = build_matrix(self.instance, self.shifts)
        analytic = det.log2_det_analytic(self.instance, self.shifts)
        exact = exact_log2_det(rows)
        self.assertLess(rel_err(analytic, exact), 1e-12, (analytic, exact))
        self.assertGreater(exact, 10000)

    def test_g1_passes_out_of_the_box(self):
        rep = det.g1_report(self.instance, self.shifts)
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertEqual(rep["dim"], 14)
        self.assertLess(abs(rep["diff"]), 1e-6)
        self.assertTrue(det.gate_g1(self.instance, self.shifts))

    def test_m_2_also_passes(self):
        rep = det.g1_report(self.instance, bd_rectangle(self.instance, m=2, t=1))
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertEqual(rep["dim"], 9)

    def test_m_4_passes(self):
        shifts = bd_rectangle(self.instance, m=4, t=1)
        rep = det.g1_report(self.instance, shifts)
        self.assertEqual(rep["dim"], 20)
        self.assertEqual(rep["status"], "PASS", rep)

    def test_g1_survives_the_1024_bit_instance(self):
        """Where the old float path died: e^m ~ 2^10240 in the entries."""
        inst, _ = gen_rsa(bits=1024, delta=0.292, seed=3)
        shifts = bd_rectangle(inst, m=3, t=1)
        t0 = time.perf_counter()
        rep = det.g1_report(inst, shifts)
        elapsed = time.perf_counter() - t0
        self.assertEqual(rep["status"], "PASS", rep)
        self.assertEqual(rep["dim"], 14)
        self.assertGreater(rep["analytic"], 40000)
        self.assertLess(elapsed, 5.0)


# ---------------------------------------------------------------------------
# 5. the gate is not a rubber stamp
# ---------------------------------------------------------------------------

class TestGateIsNotRubberStamp(unittest.TestCase):
    def _with_corrupted_closed_form(self, delta_bits, inst, shifts, order="xy"):
        """Run g1_report while the hand-derived det is off by delta_bits."""
        orig = det._analytic_and_flag

        def corrupted(instance, fam, ordr):
            value, ok = orig(instance, fam, ordr)
            return (value + delta_bits, True) if ok else (value, False)

        det._analytic_and_flag = corrupted
        try:
            return det.g1_report(inst, shifts, order=order)
        finally:
            det._analytic_and_flag = orig

    def test_a_single_perturbed_coefficient_fails_the_gate(self):
        """G1 must catch a *wrong closed form*, not merely a different input.

        Perturbing a coefficient changes the matrix itself, so the hand determinant
        and the numeric one move together and the gate correctly stays PASS. The
        failure mode G1 exists for is the closed form disagreeing with the matrix,
        so we inject a corrupted closed form instead.
        """
        inst = toy_instance()
        good = lower_family(5, random.Random(2))
        self.assertTrue(det.gate_g1(inst, good, order="xy"))
        rep = self._with_corrupted_closed_form(7.0, inst, good)
        self.assertEqual(rep["status"], "MISMATCH")
        self.assertFalse(rep["ok"])
        self.assertAlmostEqual(rep["diff"], 7.0, places=6)

    def test_wrong_e_power_fails_the_gate(self):
        """A closed form that forgets one factor of e must be caught."""
        inst = toy_instance()
        good = lower_family(4, random.Random(6))
        rep = self._with_corrupted_closed_form(-math.log2(inst.e), inst, good)
        self.assertEqual(rep["status"], "MISMATCH")
        self.assertAlmostEqual(rep["diff"], -math.log2(inst.e), places=6)

    def test_wrong_X_fails_the_gate(self):
        """A closed form using the wrong X scale must be caught."""
        inst = toy_instance()
        good = lower_family(4, random.Random(6))
        self.assertTrue(det.gate_g1(inst, good, order="xy"))
        rep = self._with_corrupted_closed_form(math.log2(3.0), inst, good)
        self.assertEqual(rep["status"], "MISMATCH")

    def test_report_carries_the_experiment_record_fields(self):
        rep = det.g1_report(toy_instance(), lower_family(4), order="xy")
        for key in ("dim", "analytic", "numeric", "diff", "rel", "tol",
                    "triangular", "status", "ok"):
            self.assertIn(key, rep)


# ---------------------------------------------------------------------------
# 6. timing budget
# ---------------------------------------------------------------------------

class TestBudget(unittest.TestCase):
    def test_g1_sweep_is_fast(self):
        """48 families, each a full gate check plus an exact determinant."""
        inst = toy_instance()
        t0 = time.perf_counter()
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
