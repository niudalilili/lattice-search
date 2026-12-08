"""E0 -- lattice_search.poly vs sympy, term by term (docs/施工文档.md §4.1).

poly.py is the trusted base of every shift family, so it gets a differential
test against an oracle written by someone else. 240 random sparse bivariate
polynomials (degrees <= 6, coefficients 0..2^64, explicit zeros kept so the
sparse representation is exercised) are pushed through mul / pow^2 / pow^3 /
add_scaled / mul_mono and compared with sympy expansions, term by term.

Two oracle properties keep the comparison honest:

  * every poly result is frozen into str-keyed dicts before comparison, because
    poly.py reuses tuple objects between input and output and tuple equality
    short-circuits on identity -- without freezing, an x/y swap is invisible;
  * on top of the direct comparison, the swallowed-x/y form is checked too
    (x^i y^j vs x^j y^i), which catches a family of sign/exponent slips.

When something disagrees the failure message carries the MINIMAL reproducer
(the smallest operand set that still disagrees), not the first random draw.

Run with:  python -m unittest discover -s tests -v
"""
import os
import random
import sys
import time
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

sympy = __import__("sympy")
from lattice_search import poly  # noqa: E402

SYMBOLS = sympy.symbols("x y")
SEED = 20261207


# --------------------------------------------------------------------------- #
# oracle helpers
# --------------------------------------------------------------------------- #

def to_sympy(p):
    """{(i, j): c} -> sympy expression (sorted first: dict order is not trusted)."""
    x, y = SYMBOLS
    expr = sympy.Integer(0)
    for (i, j), c in sorted(p.items()):
        expr += int(c) * x ** i * y ** j
    return sympy.expand(expr)


def sympy_poly_dict(expr):
    """sympy expression -> {(i, j): int}."""
    P = sympy.Poly(expr, *SYMBOLS)
    return {(int(m[0]), int(m[1])): int(c)
            for m, c in zip(P.monoms(), P.coeffs()) if c != 0}


def swap_symbols(expr):
    """x <-> y as ONE simultaneous substitution (see the note in _orbit)."""
    x, y = SYMBOLS
    return sympy.expand(expr.subs({x: y, y: x}, simultaneous=True))


def freeze(p):
    """Copy into a str-keyed dict, independent of the module under test.

    poly.py reuses the SAME tuple objects in its outputs that it received in its
    inputs, and tuple equality short-circuits on identity, so a comparison of
    raw tuples cannot distinguish x^2 y^3 from x^3 y^2. String keys cannot be
    shared that way.
    """
    return {repr((int(k[0]), int(k[1]))): int(v) for k, v in p.items() if v}


def frozen_diff(a, b):
    """First term that differs between two freeze()d dicts, else None."""
    ka, kb = set(a), set(b)
    only_a, only_b = sorted(ka - kb), sorted(kb - ka)
    if only_a or only_b:
        return "missing in oracle: {} | missing in poly: {}".format(
            [(k, a[k]) for k in only_a], [(k, b[k]) for k in only_b])
    for k in sorted(ka):
        if a[k] != b[k]:
            return "coefficient of {}: poly={} oracle={} (diff {})".format(
                k, a[k], b[k], a[k] - b[k])
    return None


def freeze_sym(p):
    """freeze() of the x<->y transposed polynomial: (i, j) -> (j, i).

    Needed because the mirrored oracle is an *expression in x and y*, not a
    key-space permutation: the value at x^3 y^2 verifies the term x^2 y^3, so
    comparing it against a raw (i, j) key would report 100% false failures.
    """
    out = {}
    for (e, f), v in p.items():
        out[repr((int(f), int(e)))] = int(v)
    return out


def bits(p):
    return max((abs(int(c)).bit_length() for c in p.values()), default=0)


# --------------------------------------------------------------------------- #
# random sparse polynomials
# --------------------------------------------------------------------------- #

def random_poly(rng, max_deg=6, max_terms=6, *, signed=True, big=2 ** 64):
    """Support inside [0, max_deg]^2, up to max_terms terms, coefficients in (-big, big).

    Explicit zero coefficients are injected on purpose: shift families with
    zero entries must survive poly.py unchanged.
    """
    box = (max_deg + 1) ** 2
    n = rng.randint(1, min(max_terms, box))
    p = {}
    for k in rng.sample(range(box), n):
        c = rng.randrange(0, big)
        if signed and rng.random() < 0.5:
            c = -c
        p[(k // (max_deg + 1), k % (max_deg + 1))] = c
    if rng.random() < 0.4:
        p[(rng.randint(0, max_deg), rng.randint(0, max_deg))] = 0
    return p


# --------------------------------------------------------------------------- #
# E0 proper: 240 random cases x 5 operations, term-by-term against sympy
# --------------------------------------------------------------------------- #

class TestE0Equivalence(unittest.TestCase):
    """Acceptance: >= 200 random cases, every op matches sympy, < 30 s."""

    N_CASES = 240
    MAX_DEG = 6
    MAX_TERMS = 6

    def setUp(self):
        self.rng = random.Random(SEED)
        self.max_coeff_bits = 0

    # -- the oracle -------------------------------------------------------
    def _orbit(self, a, b, s, pair):
        """[(op, poly result, direct oracle, swallowed-x/y oracle)] for one case.

        The third column applies x<->y to BOTH the operand and the result, so it
        is a genuine second opinion rather than a restatement of column two.
        """
        x, y = SYMBOLS
        ea, eb = to_sympy(a), to_sympy(b)
        # NB: simultaneous=True. sympy's plain subs({x: y, y: x}) applies the
        # replacements in order, so x -> y then y -> x collapses both symbols
        # onto x and silently produces garbage (found the hard way here).
        sa = swap_symbols(ea)
        sb = swap_symbols(eb)
        return [
            ("mul", poly.mul(a, b), ea * eb, sb * sa),
            ("pow2", poly.pow(a, 2), ea ** 2, sa ** 2),
            ("pow3", poly.pow(a, 3), ea ** 3, sa ** 3),
            ("add_scaled", poly.add_scaled(a, b, s), ea + s * eb, sa + s * sb),
            ("mul_mono", poly.mul_mono(a, pair[0], pair[1]),
             ea * x ** pair[0] * y ** pair[1],
             sa * y ** pair[0] * x ** pair[1]),
        ]

    def _disagreement(self, a, b, s, pair):
        """(opname, message) at the first differing term, else None."""
        for opname, got, direct, mirrored in self._orbit(a, b, s, pair):
            fz = freeze(got)
            msg = frozen_diff(fz, freeze(sympy_poly_dict(sympy.expand(direct))))
            if msg is None:
                msg = frozen_diff(fz, freeze_sym(sympy_poly_dict(sympy.expand(mirrored))))
            if msg is not None:
                return opname, msg
        return None

    def test_240_cases_match_sympy(self):
        # CPU time, not wall clock: E0 is a pure-CPU differential test, and on a
        # shared machine the wall clock is stretched by concurrent agent runs
        # (observed: 40 s wall vs 8.5-11.4 s in isolation for the same work).
        # A wall-clock guard would fail for load, not for a regression.
        t0 = time.process_time()
        failures = []
        cases = 0
        degree_ok = True
        for case in range(self.N_CASES):
            rng = self.rng
            a = random_poly(rng, self.MAX_DEG, self.MAX_TERMS)
            b = random_poly(rng, self.MAX_DEG, self.MAX_TERMS)
            s = rng.randrange(-(2 ** 64), 2 ** 64) or 1
            pair = (rng.randint(0, self.MAX_DEG), rng.randint(0, self.MAX_DEG))
            cases += 1
            self.max_coeff_bits = max(self.max_coeff_bits, bits(a), bits(b),
                                      s.bit_length() if s > 0 else (-s).bit_length())
            bad = self._disagreement(a, b, s, pair)
            if bad is not None:
                failures.append((bad[0], a, b, s, pair, bad[1]))
                if len(failures) >= 3:
                    break
            prod = poly.mul(a, b)
            da, db = poly.degree(a), poly.degree(b)
            if prod and (poly.degree(prod)[0] > da[0] + db[0]
                         or poly.degree(prod)[1] > da[1] + db[1]):
                degree_ok = False
        elapsed = time.process_time() - t0
        if failures:
            opname, a, b, s, pair, msg = failures[0]
            minimal = self._minimise(opname, a, b, s, pair)
            self.fail("\n".join([
                "E0 FAILED on op={} ({} failing case(s) before the stop)".format(
                    opname, len(failures)),
                "  first disagreement: {}".format(msg),
                "  operand a ({} terms, {} bits): {}".format(
                    len(a), bits(a), dict(sorted(a.items()))),
                "  operand b ({} terms, {} bits): {}".format(
                    len(b), bits(b), dict(sorted(b.items()))),
                "  scalar s = {}, monomial = {}".format(s, pair),
                "  MINIMAL REPRODUCER: {}".format(minimal),
                "  (seed {}; ops mul/pow2/pow3/add_scaled/mul_mono)".format(SEED),
            ]))
        self.assertGreaterEqual(cases, 200, "E0 needs >= 200 random cases")
        self.assertLess(elapsed, 30.0,
                        "E0 must use under 30 s of CPU time (wall clock on a "
                        "shared machine is stretched by concurrent agents)")
        self.assertTrue(degree_ok, "deg(product) exceeds deg(a)+deg(b)")
        print("\n  E0: {} cases x 5 ops, max |coeff| {} bits, {:.2f} s CPU".format(
              cases, self.max_coeff_bits, elapsed))

    # -- shrinking: report the smallest operand set that still disagrees ----
    def _minimise(self, opname, a, b, s, pair):
        a, b = dict(a), dict(b)
        changed = True
        while changed:
            changed = False
            for which in ("a", "b"):
                src = a if which == "a" else b
                for k in sorted(src):
                    keep = dict(src)
                    del keep[k]
                    ca, cb = (keep, b) if which == "a" else (a, keep)
                    if self._still_fails(opname, ca, cb, s, pair):
                        a, b = ca, cb
                        changed = True
                        break
                if changed:
                    break
        while pair != (0, 0):
            nxt = (pair[0] - (pair[0] > 0), pair[1] - (pair[1] > 0))
            if not self._still_fails(opname, a, b, s, nxt):
                break
            pair = nxt
        return "{} on a={} b={} s={} mono={}".format(
            opname, dict(sorted(a.items())), dict(sorted(b.items())), s, pair)

    def _still_fails(self, opname, a, b, s, pair):
        if not a or not b:
            return False
        for name, got, direct, mirrored in self._orbit(a, b, s, pair):
            if name != opname:
                continue
            fz = freeze(got)
            if frozen_diff(fz, freeze(sympy_poly_dict(sympy.expand(direct)))) is None:
                alt = freeze_sym(sympy_poly_dict(sympy.expand(mirrored)))
                return frozen_diff(fz, alt) is not None
            return True
        return False


class TestPolyEdgeCases(unittest.TestCase):
    """Edge cases random draws rarely reach; each one is a real trap."""

    def assertPolyEqual(self, got, want_expr, msg=""):
        self.assertEqual(frozen_diff(freeze(got),
                                     freeze(sympy_poly_dict(sympy.expand(want_expr)))),
                         None, msg)

    def test_pow_zero_is_one(self):
        rng = random.Random(3)
        for _ in range(20):
            a = random_poly(rng, 4, 4)
            self.assertEqual(poly.pow(a, 0), {(0, 0): 1})

    def test_empty_polynomials(self):
        self.assertEqual(poly.mul({}, {(1, 0): 5}), {})
        self.assertEqual(poly.pow({}, 3), {})
        self.assertEqual(poly.add_scaled({}, {(0, 0): 7}, 3), {(0, 0): 21})
        self.assertEqual(poly.add_scaled({(0, 0): 7}, {}, 3), {(0, 0): 7})
        self.assertEqual(poly.mul_mono({}, 2, 3), {})

    def test_cancellation_drops_terms(self):
        p = {(0, 0): 5, (1, 0): 3}
        self.assertEqual(poly.add_scaled(p, p, -1), {})

    def test_explicit_zero_terms_are_insignificant(self):
        rng = random.Random(11)
        for _ in range(20):
            a = dict(random_poly(rng, 5, 5))
            a[(9, 9)] = 0
            got = poly.mul(a, {(0, 0): 1})
            self.assertEqual(frozen_diff(freeze(got), freeze(a)), None)

    def test_negative_exponent_rejected(self):
        with self.assertRaises(ValueError):
            poly.pow({(0, 0): 1}, -1)

    def test_rsa_key_poly_powers_match_sympy(self):
        """f = x(N+1-y)+1, the polynomial every shift family is built from."""
        N = 2 ** 1024 - 1093
        f = {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}
        ef = to_sympy(f)
        for k in (1, 2, 3, 4):
            got = poly.pow(f, k)
            self.assertEqual(
                frozen_diff(freeze(got), freeze(sympy_poly_dict(ef ** k))), None,
                "rsa key poly ** {} disagrees with sympy".format(k))
            # structural facts the shift families rely on
            self.assertEqual(poly.degree(got), (k, k))
            self.assertIn((0, 0), got)
            self.assertEqual(got[(k, k)], (-1) ** k)

    def test_mul_mono_shifts_both_exponents(self):
        x, y = SYMBOLS
        rng = random.Random(77)
        for _ in range(30):
            a = random_poly(rng, 6, 6)
            ea = to_sympy(a)
            for pair in ((0, 0), (3, 0), (0, 4), (2, 5)):
                got = poly.mul_mono(a, pair[0], pair[1])
                self.assertPolyEqual(got, ea * x ** pair[0] * y ** pair[1])

    def test_oracle_actually_detects_corruption(self):
        """Negative control: if poly.py were wrong, E0 would say so."""
        a = {(2, 3): 5, (0, 0): 7}
        b = {(1, 1): 11, (4, 0): -3}
        good = poly.mul(a, b)
        want = freeze(sympy_poly_dict(sympy.expand(to_sympy(a) * to_sympy(b))))
        self.assertEqual(frozen_diff(freeze(good), want), None)
        first_key = sorted(good)[0]
        dropped = {k: v for k, v in good.items() if k != first_key}
        transposed = {(j, i): v for (i, j), v in good.items()}
        bumped_key = sorted(good)[1]
        bumped = dict(good)
        bumped[bumped_key] = bumped[bumped_key] + 1
        for corrupt in (dropped, transposed, bumped):
            self.assertNotEqual(
                frozen_diff(freeze(corrupt), want), None,
                "the oracle failed to notice a corrupted product: {}".format(corrupt))

    def test_swap_helper_is_simultaneous(self):
        """Guards the oracle itself: x<->y must swap, not collapse onto x."""
        x, y = SYMBOLS
        self.assertPolyEqual({(0, 2): 3, (1, 1): 1}, swap_symbols(3 * x ** 2 + x * y))
        self.assertEqual(sympy.expand(swap_symbols(x * y ** 2)), x ** 2 * y)


if __name__ == "__main__":
    unittest.main()
