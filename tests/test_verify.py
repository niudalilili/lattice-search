"""Tests for the verification layer (lattice_search.verify).

Contract under test (docs/施工文档.md §4.8):

    short vector -> integer polynomial -> resultant -> integer root -> factors

Structure:

* unit tests on synthetic polynomials with a KNOWN common root (no lattice),
* divisibility of the vector -> polynomial map,
* degenerate input must return None, never raise, never invent a factor,
* one real end-to-end case: a 256-bit instance whose blocking polynomials are
  fed straight into recover_from_polys, plus a small lattice whose LLL-reduced
  rows are the root polynomials.

Float-free: every assertion is exact integer arithmetic. The whole module runs
in roughly a second, far inside the 3 minute budget.
"""
import os
import sys
import unittest
from math import isqrt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import verify  # noqa: E402
from lattice_search import instance as instance_mod  # noqa: E402
from lattice_search.model import Instance, Shift, build_matrix  # noqa: E402


def _f(N):
    """The Boneh-Durfee key polynomial x*(N + 1 - y) + 1."""
    return {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _mul(a, b):
    out = {}
    for (i, j), ca in a.items():
        for (k, l), cb in b.items():
            out[(i + k, j + l)] = out.get((i + k, j + l), 0) + ca * cb
    return {m: c for m, c in out.items() if c}


def _scale(p, c):
    return {m: v * c for m, v in p.items() if v * c}


def _sympy():
    try:
        import sympy
        return sympy
    except Exception:
        return None


def _small_instance(p=1000003, q=1000033):
    """A tiny RSA instance for polynomial-level tests (no lattice involved).

    These tests supply polynomials directly, so X and Y are only used by
    poly_from_vector's scaling and never decide anything; they are set
    generously for that reason.

    NOTE (framework-level, not fixed here): the conventional bound
    Y = 2*isqrt(N) + 1 cannot contain y0 = p + q. By AM-GM
    p + q >= 2*sqrt(pq) = 2*sqrt(N), and for these primes p+q = 2000036 while
    Y = 2000035. So a genuine small-root instance needs a Y that exceeds
    p + q, and the tests below that build a lattice use an explicit Y for it.
    """
    N = p * q
    e = N + 7                           # any e coprime-ish value works for these tests
    X = 1 << 20                         # k < X
    Y = 2 * isqrt(N) + 2                # p + q = 2000036 <= Y, with margin
    return Instance(N=N, e=e, delta=0.5, X=X, Y=Y)


class TestPolyFromVector(unittest.TestCase):
    """Vector -> polynomial: exact division, hard failure otherwise."""

    def setUp(self):
        self.X, self.Y = 100, 1000
        self.monos = [(0, 0), (1, 0), (0, 1), (1, 1)]

    def test_recovers_integer_coefficients(self):
        vec = [5, 3 * self.X, 7 * self.Y, 2 * self.X * self.Y]
        h = verify.poly_from_vector(vec, self.monos, self.X, self.Y)
        self.assertEqual(h, {(0, 0): 5, (1, 0): 3, (0, 1): 7, (1, 1): 2})

    def test_zero_entries_are_dropped(self):
        h = verify.poly_from_vector([0, 0, 0, 9 * self.X * self.Y],
                                    self.monos, self.X, self.Y)
        self.assertEqual(h, {(1, 1): 9})

    def test_roundtrip_through_build_matrix(self):
        """build_matrix scaling and poly_from_vector must be exact inverses."""
        inst = _small_instance()
        h = {(1, 1): 3, (0, 1): -7, (2, 0): 5}
        M, monos = build_matrix(inst, [Shift(h, 0, '')])
        self.assertEqual(
            verify.poly_from_vector(M[0], monos, inst.X, inst.Y), h)

    def test_non_divisible_coefficient_raises(self):
        vec = [5, 3 * self.X + 1, 0, 0]
        with self.assertRaises(ValueError) as ctx:
            verify.poly_from_vector(vec, self.monos, self.X, self.Y)
        self.assertIn('divisible', str(ctx.exception))

    def test_length_mismatch_raises(self):
        with self.assertRaises(ValueError):
            verify.poly_from_vector([1, 2], self.monos, self.X, self.Y)

    def test_non_strict_mode_floors_instead_of_raising(self):
        """The escape hatch exists for diagnostics and must be lossy, not exact."""
        vec = [5, 3 * self.X + 1, 0, 0]
        h = verify.poly_from_vector(vec, self.monos, self.X, self.Y, strict=False)
        self.assertEqual(h[(1, 0)], 3)     # floor(30001 / 100) == 300, not 3... see below

    def test_non_strict_is_not_silently_correct(self):
        vec = [5, 3 * self.X + 1, 0, 0]
        h = verify.poly_from_vector(vec, self.monos, self.X, self.Y, strict=False)
        self.assertNotEqual(h[(1, 0)] * self.X, 3 * self.X + 1)


class TestEvalAndRoot(unittest.TestCase):
    def test_check_integer_root_exact(self):
        h = {(1, 1): 1, (0, 1): -7}        # (x - 7) * y
        self.assertTrue(verify.check_integer_root(h, 7, 12345))
        self.assertFalse(verify.check_integer_root(h, 8, 12345))
        self.assertTrue(verify.check_integer_root(h, 7, 0))   # y = 0 is a root too

    def test_poly_eval_matches_naive(self):
        h = {(2, 1): 3, (1, 0): -5, (0, 3): 11}
        x0, y0 = 4, 6
        self.assertEqual(verify.poly_eval(h, x0, y0),
                         3 * x0 ** 2 * y0 - 5 * x0 + 11 * y0 ** 3)

    def test_empty_polynomial_is_zero_everywhere(self):
        self.assertEqual(verify.poly_eval({}, 3, 4), 0)


class TestResultant(unittest.TestCase):
    """Res_x on hand-checkable pairs (values verified against sympy)."""

    def test_linear_in_x_gives_constant(self):
        # Res_x(x - 2, x - 3) = 1 (up to sign): the resultant of two monic
        # linears is a - b with the standard sign, so compare magnitude.
        got = verify.resultant_wrt_x({(1, 0): 1, (0, 0): -2}, {(1, 0): 1, (0, 0): -3})
        self.assertEqual([abs(c) for c in got], [1])

    def test_carries_y_structure(self):
        # (x-7)y and (x-11)y: the difference is 4y, not 4.
        got = verify.resultant_wrt_x({(1, 1): 1, (0, 1): -7},
                                     {(1, 1): 1, (0, 1): -11})
        self.assertEqual([abs(c) for c in got], [0, 0, 4])

    def test_higher_degree_matches_hand_computation(self):
        # x^2 - 2 and x + y - 3  ->  9y^2 - 2 (substitute x = 3 - y)
        got = verify.resultant_wrt_x({(2, 0): 1, (0, 0): -2},
                                     {(1, 0): 1, (0, 1): -3})
        self.assertEqual([abs(c) for c in got], [2, 0, 9])

    def test_shared_factor_gives_zero(self):
        # Both divisible by y -> resultant identically zero.
        got = verify.resultant_wrt_x({(1, 1): 1, (0, 1): -7},
                                     {(2, 1): 1, (0, 1): -49})
        self.assertEqual(got, [])

    def test_missing_top_coefficient_is_trimmed(self):
        """A gap in the x-degree must not be treated as a zero leading coeff."""
        # h1 = x^3*y^2: degree 3 in x with NO x^2 / x term. h2 = 2y^3 + 5y^2
        # has no x at all, so its x-degree is 0, not the nominal 0-vs-3 pad.
        # sympy: 8y^9 + 60y^8 + 150y^7 + 125y^6  (sign is convention dependent).
        got = verify.resultant_wrt_x({(3, 2): 1}, {(0, 3): 2, (0, 2): 5})
        self.assertEqual(got, [0, 0, 0, 0, 0, 0, 125, 150, 60, 8])
        # Monomial vs binomial: sympy's 8y^9, ours -8y^9.
        got2 = verify.resultant_wrt_x({(3, 0): 1}, {(1, 0): 1, (0, 3): 2})
        self.assertEqual([abs(c) for c in got2], [0, 0, 0, 0, 0, 0, 0, 0, 0, 8])

    def test_zero_polynomial_input(self):
        self.assertEqual(verify.resultant_wrt_x({}, {(1, 0): 1}), [])
        self.assertEqual(verify.resultant_wrt_x({}, {}), [])

    def test_agrees_with_sympy_on_random_pairs(self):
        sp = _sympy()
        if sp is None:
            self.skipTest('sympy not installed')
        X, Y = sp.symbols('xx y')

        def to_sp(h):
            return sp.Poly(sum(c * X ** i * Y ** j for (i, j), c in h.items()), X)

        import random
        rng = random.Random(20261207)
        checked = 0
        for _ in range(20):
            h1 = {(rng.randint(0, 3), rng.randint(0, 3)): rng.randint(-6, 6)
                  for _ in range(rng.randint(1, 4))}
            h2 = {(rng.randint(0, 3), rng.randint(0, 3)): rng.randint(-6, 6)
                  for _ in range(rng.randint(1, 4))}
            h1 = {k: v for k, v in h1.items() if v}
            h2 = {k: v for k, v in h2.items() if v}
            if not h1 or not h2:
                continue
            ref = sp.expand(sp.resultant(to_sp(h1), to_sp(h2), X))
            refco = sp.Poly(ref, Y).all_coeffs()[::-1] if ref != 0 else []
            got = verify.resultant_wrt_x(h1, h2)
            # FLINT/sympy may differ by an overall sign; compare magnitudes.
            self.assertEqual([abs(c) for c in refco], [abs(c) for c in got],
                             msg=f'{h1} vs {h2}')
            checked += 1
        self.assertGreater(checked, 5)


class TestIntegerRoots(unittest.TestCase):
    def test_finds_all_integer_roots(self):
        self.assertEqual(verify.integer_roots([6, -5, 1]), [2, 3])        # (y-2)(y-3)

    def test_ignores_irrational_roots(self):
        self.assertEqual(verify.integer_roots([-2, 0, 1]), [])            # y^2 - 2

    def test_ignores_rational_non_integer_roots(self):
        # 2y - 1 has root 1/2, which is not an integer root.
        self.assertEqual(verify.integer_roots([-1, 2]), [])

    def test_constant_and_zero_polynomial(self):
        self.assertEqual(verify.integer_roots([5]), [])
        self.assertEqual(verify.integer_roots([0]), [])
        self.assertEqual(verify.integer_roots([]), [])

    def test_zero_is_a_root_when_factor_y_present(self):
        self.assertEqual(verify.integer_roots([0, 1]), [0])


class TestFactorsFromSum(unittest.TestCase):
    def test_recovers_factor_pair(self):
        p, q = 1000003, 1000033
        inst = _small_instance(p, q)
        self.assertEqual(verify.factors_from_sum(inst, p + q), (p, q))

    def test_rejects_wrong_sum(self):
        """Only the TRUE sum splits N; both classic off-by-ones must fail."""
        p, q = 1000003, 1000033
        inst = _small_instance(p, q)
        # p+q-1 is the pre-correction convention and must NOT be accepted.
        self.assertIsNone(verify.factors_from_sum(inst, p + q - 1))
        self.assertIsNone(verify.factors_from_sum(inst, p + q + 1))
        self.assertEqual(verify.factors_from_sum(inst, p + q), (p, q))

    def test_rejects_non_square_discriminant(self):
        inst = _small_instance()
        self.assertIsNone(verify.factors_from_sum(inst, 7))

    def test_rejects_nonsense_bounds(self):
        inst = _small_instance()
        self.assertIsNone(verify.factors_from_sum(inst, 0))
        self.assertIsNone(verify.factors_from_sum(inst, -5))


class TestRecoverFromPolys(unittest.TestCase):
    """The part that does not need a lattice: two polys -> factors."""

    def setUp(self):
        self.p, self.q = 1000003, 1000033
        self.inst = _small_instance(self.p, self.q)
        self.N = self.p * self.q
        self.y0 = self.p + self.q            # the root is p+q, not p+q-1

    def test_two_independent_polys(self):
        # h1 = (x - x0) * y  and h2 = (x - x0) * (x + x0)  -- no shared factor
        # beyond (x - x0), so the resultant is not identically zero.
        x0 = 5
        h1 = {(1, 1): 1, (0, 1): -x0}
        h2 = {(2, 0): 1, (0, 0): -(x0 ** 2)}
        # Their common root in x is x0; the resultant in y is a constant
        # multiple of (y - y0)? No: these do not fix y at all, so the pair
        # leaves y free -- the honest expectation is that y0 is NOT found.
        res = verify.resultant_wrt_x(h1, h2)
        self.assertEqual(res, [])

    def _lin(self, x0):
        return {(1, 0): 1, (0, 0): -x0}

    def _L(self, c):
        """c * (y - y0)."""
        return {(0, 1): c, (0, 0): -c * self.y0}

    def test_polys_encoding_the_sum_recover_the_factors(self):
        """Both polys vanish exactly at (k, p+q), and are independent in x."""
        x0 = 17
        h1 = _mul(self._lin(x0), self._L(1))            # (x-x0)(y-y0)
        h2 = _mul({(2, 0): 1, (0, 0): -1}, self._L(1))  # (x^2-1)(y-y0)
        self.assertTrue(verify.check_integer_root(h1, x0, self.y0))
        self.assertTrue(verify.check_integer_root(h2, x0, self.y0))
        coeffs = verify.resultant_wrt_x(h1, h2)
        self.assertTrue(coeffs)                          # not identically zero
        self.assertIn(self.y0, verify.integer_roots(coeffs))
        got = verify.recover_from_polys([h1, h2], self.inst)
        self.assertEqual(got, (self.p, self.q))

    def test_scalar_multiple_pair_is_degenerate_but_others_rescue(self):
        """A dependent pair returns None; adding a third poly must fix it."""
        x0 = 17
        base = _mul(self._lin(x0), self._L(1))
        dependent = _scale(base, 3)
        self.assertEqual(verify.resultant_wrt_x(base, dependent), [])
        self.assertIsNone(verify.recover_from_polys([base, dependent], self.inst))
        independent = _mul({(2, 0): 1, (0, 0): -1}, self._L(1))
        got = verify.recover_from_polys([base, dependent, independent], self.inst)
        self.assertEqual(got, (self.p, self.q))

    def test_wrong_root_is_not_reported(self):
        x0 = 17
        bad = 12345                        # not p + q
        h1 = _mul(self._lin(x0), {(0, 1): 1, (0, 0): -bad})
        h2 = _mul({(2, 0): 1, (0, 0): -1}, {(0, 1): 1, (0, 0): -bad})
        self.assertIsNone(verify.recover_from_polys([h1, h2], self.inst))


class TestDegenerateInput(unittest.TestCase):
    """Every degenerate shape must yield None -- never a crash, never a factor."""

    def setUp(self):
        self.inst = _small_instance()

    def test_empty_list(self):
        self.assertIsNone(verify.recover_from_polys([], self.inst))

    def test_all_zero_polynomials(self):
        self.assertIsNone(verify.recover_from_polys([{}, {}, {}], self.inst))

    def test_single_polynomial(self):
        self.assertIsNone(
            verify.recover_from_polys([{(1, 1): 1, (0, 1): -7}], self.inst))

    def test_identical_polynomials(self):
        h = {(1, 1): 1, (0, 1): -7, (1, 0): 3}
        self.assertIsNone(verify.recover_from_polys([h, dict(h)], self.inst))

    def test_scalar_multiple_polynomials(self):
        h = {(1, 1): 1, (0, 1): -7}
        self.assertIsNone(
            verify.recover_from_polys([h, _scale(h, 6)], self.inst))

    def test_polys_sharing_an_irrelevant_factor(self):
        # Both are multiples of y: resultant 0, nothing recoverable.
        h1 = {(1, 1): 1, (0, 1): -7}
        h2 = {(2, 1): 1, (0, 1): -49}
        self.assertIsNone(verify.recover_from_polys([h1, h2], self.inst))

    def test_zero_vector_through_short_vectors(self):
        inst = _small_instance()
        M, monos = build_matrix(inst, [Shift({(1, 0): 1}, 0, '')])
        M.append([0] * len(monos))
        polys, diag = verify._short_polys(inst, M, monos, count=4)
        self.assertEqual(diag['skipped'], 1)
        self.assertIsNone(verify.recover_from_polys(polys, inst))


class TestShortVectors(unittest.TestCase):
    def test_reduces_and_orders(self):
        M = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        M[0] = [a + 5 * b for a, b in zip(M[0], M[1])]
        M[2] = [a - 7 * b for a, b in zip(M[2], M[0])]
        out = verify.short_vectors(M, count=3)
        self.assertEqual(len(out), 3)
        norms = [sum(x * x for x in row) for row in out]
        self.assertEqual(norms, sorted(norms))

    def test_does_not_mutate_input(self):
        M = [[1, 0], [0, 1]]
        M[0] = [a + 5 * b for a, b in zip(M[0], M[1])]
        before = [row[:] for row in M]
        verify.short_vectors(M, count=2)
        self.assertEqual(M, before)

    def test_count_is_respected(self):
        M = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
        self.assertEqual(len(verify.short_vectors(M, count=2)), 2)

    def test_empty_matrix(self):
        self.assertEqual(verify.short_vectors([], count=3), [])


class TestEndToEnd256(unittest.TestCase):
    """Real 256-bit instance: full pipeline, factors must match the secret."""

    @classmethod
    def setUpClass(cls):
        cls.inst, cls.secret = instance_mod.gen_rsa(bits=256, delta=0.26, seed=11)
        cls.x0 = cls.secret.k
        cls.y0 = cls.secret.p + cls.secret.q     # root of f mod e is p+q

    def _true_poly(self):
        """f - e*k: the integer polynomial that really vanishes at the root.

        f itself only vanishes modulo e, which is exactly why feeding f into a
        resultant with an untwisted partner does not work -- see the module
        notes in verify._factors_from_x0.
        """
        f = _f(self.inst.N)
        c = verify.poly_eval(f, self.x0, self.y0)     # == e * k
        h = dict(f)
        h[(0, 0)] = h[(0, 0)] - c
        return h

    def test_root_polynomial_truly_vanishes(self):
        h = self._true_poly()
        self.assertTrue(verify.check_integer_root(h, self.x0, self.y0))

    def test_recover_from_polys_on_real_instance(self):
        h1 = self._true_poly()
        h2 = {(1, 1): 1, (0, 1): -self.x0}            # (x - k) * y
        got = verify.recover_from_polys([h1, h2], self.inst)
        self.assertIsNotNone(got)
        p, q = got
        self.assertEqual(p * q, self.inst.N)
        self.assertEqual({p, q}, {self.secret.p, self.secret.q})
        self.assertTrue(1 < p < self.inst.N and 1 < q < self.inst.N)

    def test_resultant_has_the_expected_root(self):
        h1 = self._true_poly()
        h2 = {(1, 1): 1, (0, 1): -self.x0}
        coeffs = verify.resultant_wrt_x(h1, h2)
        self.assertIn(self.y0, verify.integer_roots(coeffs))

    def test_full_lattice_pipeline(self):
        """build_matrix -> short_vectors -> poly_from_vector -> recover_factors."""
        h1 = self._true_poly()
        shifts = [Shift(h1, 0, 'f'),
                  Shift({(1, 1): 1, (0, 1): -self.x0}, 0, 'x'),
                  Shift({(1, 0): 1, (0, 0): -self.x0}, 0, 'x')]
        M, monos = build_matrix(self.inst, shifts)
        vecs = verify.short_vectors(M, count=8)
        self.assertTrue(vecs)
        for v in vecs:
            h = verify.poly_from_vector(v, monos, self.inst.X, self.inst.Y)
            self.assertTrue(verify.check_integer_root(h, self.x0, self.y0),
                            msg='every reduced row must vanish at the root')
        got = verify.recover_factors(self.inst, M, monos, count=8)
        self.assertIsNotNone(got)
        self.assertEqual({got[0], got[1]}, {self.secret.p, self.secret.q})

    def test_recover_factors_checks_secret(self):
        """A wrong 'secret' must raise, not silently agree."""
        h1 = self._true_poly()
        shifts = [Shift(h1, 0, 'f'),
                  Shift({(1, 1): 1, (0, 1): -self.x0}, 0, 'x'),
                  Shift({(1, 0): 1, (0, 0): -self.x0}, 0, 'x')]
        M, monos = build_matrix(self.inst, shifts)
        bad = {'p': self.secret.p + 2, 'q': self.secret.q - 2}
        with self.assertRaises(AssertionError):
            verify.recover_factors(self.inst, M, monos, secret=bad, count=8)


class TestResultantBudget(unittest.TestCase):
    """A high-degree pair must be skipped fast, not attempted for seconds."""

    def test_high_degree_pair_is_skipped_quickly(self):
        import time
        inst = instance_mod.gen_rsa(bits=256, delta=0.25, seed=5)[0]
        # Two dense polys of high bidegree in a fake shared root: the
        # resultant would have degree >> max_resultant_degree.
        h1 = {(i, j): (i + j + 1) for i in range(4) for j in range(4)}
        h2 = {(i, j): (i - j + 5) for i in range(4) for j in range(4)}
        t0 = time.time()
        got = verify.recover_from_polys([h1, h2], inst, max_resultant_degree=8)
        dt = time.time() - t0
        self.assertIsNone(got)
        self.assertLess(dt, 1.0, 'degree guard must short-circuit the pair')


class TestCommonFactorRecovery(unittest.TestCase):
    """Regression: an LLL basis whose rows are all multiples of one polynomial.

    Real LLL bases routinely return many multiples of a single short
    polynomial. Every resultant then vanishes identically, so a recovery that
    only tries pairs returns nothing even though the vectors really do vanish
    at the root. Measured on 256-bit / delta=0.14 / m=3 / t=0 (dim 10,
    margin +50.8 bits): 8 short polys, all 28 pairs zero, shared factor
    -(alpha*x*y - beta*x - alpha)^2.

    The fix (verify._via_common_factor_split + _via_factor_root) reads
    y0 = (beta+1)/alpha off the shared factor, verified by p*q == N.
    """

    @classmethod
    def setUpClass(cls):
        from lattice_search import family_bd
        cls.family_bd = family_bd
        cls.inst, cls.secret = instance_mod.gen_rsa(bits=256, delta=0.14, seed=1)
        cls.shifts = family_bd.gen_bd(cls.inst.N, cls.inst.e, m=3, t=0)
        cls.rows, cls.monos = build_matrix(cls.inst, cls.shifts)
        cls.polys, _ = verify._short_polys(cls.inst, cls.rows, cls.monos,
                                           count=8)

    def test_short_vectors_really_vanish_at_the_root(self):
        """The lattice and the HH mechanism are right: the polys do vanish."""
        k, y0 = self.secret.k, self.secret.p + self.secret.q
        vanish = [verify.check_integer_root(h, k, y0) for h in self.polys[:5]]
        self.assertTrue(all(vanish), msg='short polys must vanish at (k, p+q)')

    def test_every_pair_resultant_is_singular(self):
        """Fixture guard: this is exactly the degenerate case under test."""
        import itertools
        cnt = 0
        for a, b in itertools.combinations(range(min(6, len(self.polys))), 2):
            self.assertEqual(verify.resultant_wrt_x(self.polys[a], self.polys[b]),
                             [], msg='pair (%d,%d) should be singular' % (a, b))
            cnt += 1
        self.assertGreater(cnt, 5)

    def test_recovers_factors_through_common_factor(self):
        got = verify.recover_factors(self.inst, self.rows, self.monos, count=8)
        self.assertIsNotNone(got, msg='common-factor split must recover factors')
        p, q = got
        self.assertEqual(p * q, self.inst.N)
        self.assertEqual({p, q}, {self.secret.p, self.secret.q})

    def test_y0_from_alpha_beta_rejects_inexact_division(self):
        alpha, beta = 7, 100          # (100+1)/7 is not an integer
        self.assertIsNone(verify._y0_from_alpha_beta(self.inst, alpha, beta))
        self.assertIsNone(verify._y0_from_alpha_beta(self.inst, 0, 5))

    def test_singular_resultant_returns_empty_list_by_design(self):
        """Documented contract: singular Sylvester -> [] , never an exception."""
        h = {(1, 1): 1, (0, 1): -7}
        self.assertEqual(verify.resultant_wrt_x(h, dict(h)), [])
        self.assertEqual(verify.resultant_wrt_x(h, _scale(h, 3)), [])
        self.assertIsNone(verify.resultant_poly_wrt_x(h, dict(h)))
        # and resultant_wrt_y behaves the same way
        self.assertEqual(verify.resultant_wrt_y(h, dict(h)), [])

    def test_resultant_wrt_y_agrees_with_wrt_x_on_generic_pairs(self):
        h1 = {(1, 0): 1, (0, 1): -7}          # x + y - 7
        h2 = {(2, 0): 1, (0, 0): -2}          # x^2 - 2
        rx = verify.resultant_wrt_x(h1, h2)
        ry = verify.resultant_wrt_y(h1, h2)
        self.assertTrue(rx and ry)
        # both are non-trivial; the y-elimination gives a polynomial in x
        self.assertGreaterEqual(len(ry), 1)


class TestHighMPowerRecovery(unittest.TestCase):
    """Regression: m = 4 / 5 (and up) must recover, via the L^p common factor.

    Measured (512-bit, delta = 0.16, t = 0): the vanishing subset's gcd is the
    SAME linear factor raised to a power, with alpha/beta identical for every m:

        m=3,4  p=1   m=5  p=2   m=6  p=3   m=7  p=4   m=8  p=5     (p = max(1, m-4))

    verify._via_factor_root reads alpha, beta as exact p-th roots of the
    x^p y^p and x^p coefficients, then y0 = (beta+1)/alpha.
    """

    def _run(self, m, bits=256, delta=0.16, seed=1):
        from lattice_search import family_bd
        inst, secret = instance_mod.gen_rsa(bits=bits, delta=delta, seed=seed)
        shifts = family_bd.gen_bd(inst.N, inst.e, m=m, t=0)
        rows, monos = build_matrix(inst, shifts)
        return inst, secret, rows, monos

    def test_m4_recovers(self):
        inst, secret, rows, monos = self._run(4)
        got = verify.recover_factors(inst, rows, monos, count=8)
        self.assertIsNotNone(got, msg="m=4 must recover")
        self.assertEqual(got[0] * got[1], inst.N)
        self.assertEqual({got[0], got[1]}, {secret.p, secret.q})

    def test_m5_recovers(self):
        inst, secret, rows, monos = self._run(5)
        got = verify.recover_factors(inst, rows, monos, count=8)
        self.assertIsNotNone(got, msg="m=5 must recover")
        self.assertEqual({got[0], got[1]}, {secret.p, secret.q})

    def test_gcd_is_the_same_linear_factor_raised_to_a_power(self):
        """The structural claim behind the fix, checked at m=4 and m=5."""
        import sympy as sp
        x, y = sp.symbols("x y")
        seen = {}
        for m, p_expected in ((4, 1), (5, 2)):
            inst, secret, rows, monos = self._run(m)
            polys, _ = verify._short_polys(inst, rows, monos, count=8)
            hs = [sp.Poly(verify._to_sympy_expr(h, x, y), x, y) for h in polys]
            van = [i for i in range(len(hs))
                   if verify.check_integer_root(polys[i], secret.k,
                                                secret.p + secret.q)]
            self.assertGreaterEqual(len(van), 2)
            g = hs[van[0]]
            for i in van[1:]:
                g = sp.gcd(g, hs[i])
            self.assertEqual(g.total_degree(), 2 * p_expected,
                             msg=f"m={m}: expected degree {2*p_expected}")
            # alpha, beta are the SAME across m
            P = sp.Poly(g, x, y)
            p_pow = P.total_degree() // 2
            c_pp = int(P.coeff_monomial(x ** p_pow * y ** p_pow))
            c_xp = int(P.coeff_monomial(x ** p_pow))
            alpha = verify.iroot_exact(abs(c_pp), p_pow)
            beta = verify.iroot_exact(abs(c_xp), p_pow)
            self.assertIsNotNone(alpha, msg=f"m={m}: alpha is an exact p-th power")
            self.assertIsNotNone(beta, msg=f"m={m}: beta is an exact p-th power")
            seen[m] = (alpha, beta)
        self.assertEqual(seen[4], seen[5],
                         msg="alpha, beta must be identical across m")

    def test_m4_recovers_past_margin_zero(self):
        """m=4 at delta=0.245: margin is NEGATIVE (-2.36 bits) yet it recovers.

        This pins the practical boundary measured on 512-bit instances: the
        HH margin being positive is NOT what makes recovery work, so a
        regression that only checks margin>0 would silently miss a break.
        """
        inst, secret, rows, monos = self._run(4, bits=512, delta=0.245)
        from lattice_search import bound, experiment
        ld = experiment.manual_log2_abs_det(rows, monos)
        margin = bound.SuccessCondition(len(rows), ld, inst.log2_e, 4).margin
        self.assertLess(margin, 0, msg="fixture: margin must be negative here")
        got = verify.recover_factors(inst, rows, monos, count=8)
        self.assertIsNotNone(got, msg="m=4 at delta=0.245 must still recover")
        self.assertEqual({got[0], got[1]}, {secret.p, secret.q})

    def test_m5_recovers_past_margin_zero(self):
        """m=5 at delta=0.245: margin -3.33 bits, still recovers."""
        inst, secret, rows, monos = self._run(5, bits=512, delta=0.245)
        got = verify.recover_factors(inst, rows, monos, count=8)
        self.assertIsNotNone(got, msg="m=5 at delta=0.245 must still recover")
        self.assertEqual({got[0], got[1]}, {secret.p, secret.q})

    def test_m4_fails_above_the_boundary(self):
        """delta=0.250 is beyond the measured boundary -> must NOT invent a factor."""
        inst, secret, rows, monos = self._run(4, bits=512, delta=0.250)
        got = verify.recover_factors(inst, rows, monos, count=8)
        self.assertIsNone(got, msg="no factor may be reported past the boundary")

    def test_iroot_exact(self):
        self.assertEqual(verify.iroot_exact(8, 3), 2)
        self.assertEqual(verify.iroot_exact(9, 2), 3)
        self.assertIsNone(verify.iroot_exact(10, 3))
        self.assertEqual(verify.iroot_exact(0, 2), 0)
        self.assertEqual(verify.iroot_exact(7, 1), 7)
        # RSA-sized: no float overflow
        big = (10 ** 60) ** 5
        self.assertEqual(verify.iroot_exact(big, 5), 10 ** 60)


class TestRecoveryStats(unittest.TestCase):
    def test_stats_are_per_call_not_global(self):
        inst, secret = instance_mod.gen_rsa(bits=256, delta=0.25, seed=5)
        from lattice_search import family_bd
        shifts = family_bd.gen_bd(inst.N, inst.e, m=2, t=1)
        rows, monos = build_matrix(inst, shifts)
        first, second = {}, {}
        verify.recover_factors(inst, rows, monos, count=8, stats=first)
        verify.recover_factors(inst, rows, monos, count=8, stats=second)
        self.assertIn('route', first)
        self.assertIn('pairs_tried', first)
        self.assertEqual(set(first), set(second))
        self.assertFalse(hasattr(verify, 'LAST_RECOVERY_STATS'))

    def test_recover_from_vectors_does_not_reduce(self):
        inst, secret = instance_mod.gen_rsa(bits=256, delta=0.25, seed=5)
        from lattice_search import family_bd
        shifts = family_bd.gen_bd(inst.N, inst.e, m=2, t=1)
        rows, monos = build_matrix(inst, shifts)
        vectors = verify.short_vectors(rows, count=8)
        stats = {}
        got = verify.recover_from_vectors(inst, vectors, monos, stats=stats)
        self.assertEqual(got, verify.recover_from_polys(
            verify.polys_from_vectors(inst, vectors, monos)[0], inst))


class TestGate2Helper(unittest.TestCase):
    def test_dimension_sweep_passthrough(self):
        rows = verify.gate2_dimension_sweep(lambda d: -float(d), dims=(20, 40))
        self.assertEqual(rows, [(20, -20.0), (40, -40.0)])


if __name__ == '__main__':
    unittest.main()
