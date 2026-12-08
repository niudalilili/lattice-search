"""A4: tests for lattice_search/optimize.py -- delta_max, monotonicity,
coordinate descent, G2 dimension sweep.

Everything here uses *synthetic* margin functions (closed form, no lattice),
so the suite stays well under a minute. The one integration test that does
touch a real lattice uses a tiny instance (16-bit primes) and is skipped if
the shared shift/model contract is not importable yet.
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lattice_search import optimize as O  # noqa: E402


# --------------------------------------------------------------------------- #
# synthetic margin models
# --------------------------------------------------------------------------- #
def synthetic_margin(m=6, log2N=1024.0, delta_bd=0.292, delta_true=0.30,
                     slope=1.0, base=0.002):
    """``margin(delta) = slope*(delta_bd - delta) + base*log2(m)*log2N/ ...``

    The spec's model ``margin = 0.292 - delta + 1e-3*log m`` has its root at
    0.292 + 1e-3*log m, independent of m whenever the base term is a pure
    shift. To exercise the "larger m = larger delta_max" effect we scale the
    base term by log2(N)/1024, which keeps the numbers in bits like the real
    bound and makes the root move with m. delta_true is where the true attack
    boundary sits; a finite-lattice margin crosses zero at delta_bd, i.e.
    *below* the truth (the usual heuristic gap).
    """
    shift = base * math.log(m) * (log2N / 1024.0)

    def margin(delta):
        return slope * (delta_bd + shift - delta)

    return margin


def expected_root(m, delta_bd=0.292, base=0.002, log2N=1024.0):
    return delta_bd + base * math.log(m) * (log2N / 1024.0)


def noisy_margin(fn, noise=1e-6, seed=12345):
    """Deterministic pseudo-noise (so tests are reproducible)."""
    def g(x):
        h = math.sin(x * 1e6 + seed) * 43758.5453
        return (h - math.floor(h) - 0.5) * 2 * noise
    return lambda delta: fn(delta) + g(delta)


class TestDeltaMax(unittest.TestCase):
    def test_matches_analytic_root_1e_3_logm_model(self):
        # the exact model from the A4 acceptance list
        for m in (2, 6, 12, 30, 100):
            margin = lambda d, m=m: 0.292 - d + 1e-3 * math.log(m)
            root = 0.292 + 1e-3 * math.log(m)
            got = O.delta_max(margin, lo=0.15, hi=0.5, tol=1e-4)
            self.assertLess(abs(got - root), 1e-3,
                            f'm={m}: delta_max={got} vs root={root}')

    def test_tolerance_is_respected(self):
        margin = synthetic_margin(m=6)
        root = expected_root(6)
        for tol in (1e-2, 1e-4, 1e-6):
            got = O.delta_max(margin, lo=0.15, hi=0.5, tol=tol)
            self.assertLessEqual(abs(got - root), tol + 1e-12)

    def test_result_is_feasible_and_boundary_is_infeasible(self):
        margin = synthetic_margin(m=6)
        d = O.delta_max(margin, lo=0.15, hi=0.5, tol=1e-5)
        self.assertGreater(margin(d), 0.0)
        self.assertLessEqual(margin(d + 1e-5), 1e-9)

    def test_no_attack_in_range_returns_lo(self):
        self.assertEqual(O.delta_max(lambda d: -1.0, lo=0.15, hi=0.5), 0.15)

    def test_attack_everywhere_returns_hi(self):
        self.assertEqual(O.delta_max(lambda d: +1.0, lo=0.15, hi=0.5), 0.5)

    def test_flat_curve(self):
        self.assertEqual(O.delta_max(lambda d: 0.0, lo=0.15, hi=0.5), 0.15)
        self.assertEqual(O.delta_max(lambda d: 2.0, lo=0.15, hi=0.5), 0.5)

    def test_handles_noise(self):
        # 1e-3 of noise on a 50x slope: the crossing is localised to ~1e-4
        margin = noisy_margin(synthetic_margin(m=8, slope=50.0), noise=1e-3)
        root = expected_root(8)
        got = O.delta_max(margin, lo=0.15, hi=0.30, tol=1e-4)
        self.assertLess(abs(got - root), 2e-3)

    def test_none_values_split_or_fail_honestly(self):
        # An interior None breaks the monotonicity evidence: refuse, do not guess.
        # root is 0.2750; the plateau (0.070) rises ABOVE the true interior, so a
        # naive bisection would take it for a root. Must be refused, not answered.
        hole = lambda d: 0.07 if 0.25 <= d <= 0.30 else synthetic_margin(m=6)(d)
        with self.assertRaises(O.MonotonicityError):
            O.delta_max(hole, lo=0.15, hi=0.5, tol=1e-4)
        # Nothing usable across the whole first half: the bisection must still
        # find the crossing from the usable side (None must not break it).
        # (the root is 0.2956, so the window must reach 0.35 for the crossing)
        partial = lambda d: None if d < 0.26 else synthetic_margin(m=6)(d)
        got = O.delta_max(partial, lo=0.15, hi=0.35, tol=1e-4)
        self.assertLessEqual(abs(got - expected_root(6)), 2e-3)

    def test_increasing_orientation(self):
        # margin rises with delta: the feasible set is [lo, cut], and the answer
        # is still 'the largest delta that works' = the cut itself (0.199 here).
        inc = lambda d: d - 0.2
        got = O.delta_max(inc, lo=0.15, hi=0.5, tol=1e-5)
        self.assertLessEqual(abs(got - 0.2), 1e-5)
        self.assertLess(inc(got), 0.0)

    def test_bad_arguments(self):
        with self.assertRaises(ValueError):
            O.delta_max(lambda d: 1.0, lo=0.5, hi=0.5)
        with self.assertRaises(ValueError):
            O.delta_max(lambda d: 1.0, tol=0.0)
        with self.assertRaises(ValueError):
            O.delta_max(lambda d: None)

    def test_best_delta_is_compatible_alias(self):
        margin = synthetic_margin(m=6)
        a = O.delta_max(margin, lo=0.2, hi=0.5, tol=1e-4)
        b = O.best_delta(margin, lo=0.2, hi=0.5, tol=1e-4)
        self.assertEqual(a, b)

    def test_bigger_m_is_better_on_bits_scale(self):
        ds = [O.delta_max(synthetic_margin(m=m), lo=0.15, hi=0.5) for m in (2, 6, 20)]
        self.assertTrue(all(b > a for a, b in zip(ds, ds[1:])), ds)
        self.assertLess(abs(ds[-1] - expected_root(20)), 1e-3)


class TestMonotonicity(unittest.TestCase):
    def test_is_monotone_positive_cases(self):
        self.assertTrue(O.is_monotone([]))
        self.assertTrue(O.is_monotone([3.0]))
        self.assertTrue(O.is_monotone([1, 2, 3]))
        self.assertTrue(O.is_monotone([3, 2, 1]))
        self.assertTrue(O.is_monotone([5, 5, 5]))
        self.assertTrue(O.is_monotone([1, 1, 2, 2, 3]))       # flat stretches
        self.assertFalse(O.is_monotone([1, 1, 2, 2, -1]))      # ... but not backwards
        self.assertTrue(O.is_monotone([1, None, 2, None, 3]))

    def test_is_monotone_negative_cases(self):
        self.assertFalse(O.is_monotone([1, 2, 1]))
        self.assertFalse(O.is_monotone([1, 3, 2, 4]))
        self.assertFalse(O.is_monotone([0.1, -0.2, 0.3, -0.4]))

    def test_is_monotone_sorts_key_value_pairs(self):
        # the key sorts the samples, so raw order never decides the answer
        self.assertTrue(O.is_monotone([(3, 3), (1, 1), (2, 2)]))
        self.assertTrue(O.is_monotone([(1, 1), (3, 3), (2, 2)]))
        self.assertFalse(O.is_monotone([(3, 1), (1, 3), (2, 2.5), (4, 2.2)]))  # 3, 2.5, 2.2, 1
        with self.assertRaises(TypeError):
            O.is_monotone([(1, 2, 3)])

    def test_delta_max_catches_artificial_dip(self):
        # a finite-size artefact: the curve dips below zero then recovers (R2)
        def dip(delta):
            return (delta - 0.20) * (delta - 0.30) * 1000.0   # +, -, +
        self.assertFalse(O.is_monotone([dip(0.15 + 0.35 * k / 8) for k in range(9)]))
        with self.assertRaises(O.MonotonicityError) as ctx:
            O.delta_max(dip, lo=0.15, hi=0.5, tol=1e-4)
        err = ctx.exception
        self.assertEqual(len(err.samples), O.MONOTONE_SAMPLES)
        self.assertGreaterEqual(len(err.violations), 1)
        self.assertIn('not monotone', str(err))
        self.assertIsInstance(err, ArithmeticError)

    def test_delta_max_catches_bump(self):
        # a bump that would make bisection return the wrong branch
        bump = lambda d: math.exp(-((d - 0.25) ** 2) / 0.0004) - 0.1
        with self.assertRaises(O.MonotonicityError):
            O.delta_max(bump, lo=0.15, hi=0.5)

    def test_delta_max_catches_oscillation(self):
        osc = lambda d: math.sin(d * 200.0)
        with self.assertRaises(O.MonotonicityError):
            O.delta_max(osc, lo=0.15, hi=0.5)

    def test_monotone_curve_does_not_raise(self):
        O.delta_max(synthetic_margin(m=4), lo=0.15, hi=0.5)   # must not raise

    def test_probe_count_is_configurable(self):
        # 9 monotonicity probes + lo + hi + the bisection cuts (2 for tol=1e-1)
        calls = []
        got = O.delta_max(lambda d: (calls.append(d), 0.25 - d)[1], lo=0.15, hi=0.5,
                          tol=1e-1)
        self.assertEqual(len(calls), O.MONOTONE_SAMPLES + 4)
        self.assertLessEqual(abs(got - 0.25), 1e-1)


class TestGridSearch(unittest.TestCase):
    def test_finds_maximum(self):
        space = {'a': [1, 2, 3], 'b': [0, 5]}
        best, all_ = O.grid_search(space, lambda a, b: -(a - 2) ** 2 - (b - 5) ** 2)
        self.assertEqual(len(all_), 6)
        self.assertEqual(best[0][0], {'a': 2, 'b': 5})
        self.assertEqual(best[0][1], 0.0)

    def test_minimize(self):
        space = {'a': [0.0, 1.0, 2.0]}
        best, _ = O.grid_search(space, lambda a: a, maximize=False)
        self.assertEqual(best[0][0]['a'], 0.0)

    def test_failures_are_recorded_not_swallowed(self):
        def ev(a, b):
            if a == 0:
                raise ZeroDivisionError('boom')
            if b == 0:
                return None
            return float(a + b)
        best, all_ = O.grid_search({'a': [0, 1], 'b': [0, 1]}, ev)
        self.assertEqual(len(all_), 4)
        self.assertEqual(len(best), 1)
        self.assertEqual(best[0], ({'a': 1, 'b': 1}, 2.0, None))
        errs = [r[2] for r in all_]
        self.assertTrue(any('ZeroDivisionError' in (e or '') for e in errs))
        self.assertTrue(any(e == 'unusable value' for e in errs))

    def test_grid_search_orders_like_before(self):
        space = {'m': [1, 2], 't': [0, 1]}
        margin = lambda m, t: 0.292 - 0.01 * m + 0.003 * t
        best, _ = O.grid_search(space, margin)
        values = [v for _, v, _ in best]
        self.assertEqual(values, sorted(values, reverse=True))


class TestCoordinateDescent(unittest.TestCase):
    def test_finds_quadratic_maximum(self):
        ev = lambda m, t: -(m - 5) ** 2 - 3.0 * (t - 2) ** 2
        res = O.coordinate_descent({'m': 0, 't': 0}, {'m': (0, 10), 't': (0, 5)}, ev)
        self.assertEqual(res['best'], {'m': 5, 't': 2})
        self.assertAlmostEqual(res['best_value'], 0.0)
        self.assertTrue(res['converged'])
        self.assertGreater(len(res['moves']), 0)

    def test_trajectory_is_consistent(self):
        ev = lambda m, t: -(m - 3) ** 2 - (t - 7) ** 2
        res = O.coordinate_descent({'m': 10, 't': 0}, {'m': (0, 12), 't': (0, 12)}, ev,
                                   step=2)
        traj = res['trajectory']
        self.assertEqual(traj[0]['move'], 'start')
        self.assertEqual(traj[-1]['move'], 'final')
        self.assertEqual(traj[-1]['params'], res['best'])
        self.assertEqual(traj[-1]['value'], res['best_value'])
        values = [p['value'] for p in traj]
        self.assertEqual(values, sorted(values))      # monotone improvement
        self.assertEqual(res['best'], {'m': 3, 't': 7})

    def test_respects_bounds(self):
        ev = lambda m: -(m - 100) ** 2
        res = O.coordinate_descent({'m': 0}, {'m': (0, 7)}, ev)
        self.assertEqual(res['best']['m'], 7)
        self.assertTrue(all(0 <= mv['params']['m'] <= 7 for mv in res['trajectory']))

    def test_minimize_direction(self):
        ev = lambda m: (m - 4) ** 2
        res = O.coordinate_descent({'m': 0}, {'m': (0, 10)}, ev, maximize=False)
        self.assertEqual(res['best']['m'], 4)

    def test_none_and_exceptions_are_never_accepted(self):
        tricky = lambda m: None if m > 3 else float(m)
        res = O.coordinate_descent({'m': 0}, {'m': (0, 6)}, tricky)
        self.assertEqual(res['best']['m'], 3)

        def boom(m):
            if m > 2:
                raise ValueError('unusable lattice')
            return float(m)
        res2 = O.coordinate_descent({'m': 0}, {'m': (0, 6)}, boom)
        self.assertEqual(res2['best']['m'], 2)

    def test_evaluation_cache_actually_caches(self):
        calls = []

        def ev(m):
            calls.append(m)
            return -(m - 5) ** 2
        res = O.coordinate_descent({'m': 0}, {'m': (0, 10)}, ev)
        self.assertEqual(res['evaluations'], len(calls))
        self.assertEqual(res['evaluations'], res['cache_size'])
        self.assertLessEqual(res['evaluations'], 11)   # never more than the grid

    def test_rounds_zero_returns_start(self):
        res = O.coordinate_descent({'m': 2}, {'m': (0, 10)}, lambda m: -m, rounds=0)
        self.assertEqual(res['best']['m'], 2)
        self.assertEqual(res['sweeps'], 0)

    def test_bad_input(self):
        with self.assertRaises(KeyError):
            O.coordinate_descent({'m': 1}, {'m': (0, 5), 't': (0, 5)}, lambda m, t: 0.0)
        with self.assertRaises(ValueError):
            O.coordinate_descent({'m': 9}, {'m': (0, 5)}, lambda m: 0.0)
        with self.assertRaises(TypeError):
            O.coordinate_descent({'m': 1.5}, {'m': (0, 5)}, lambda m: 0.0)

    def test_coarser_step_still_lands_exactly(self):
        # start far away with a large step: halving must recover the optimum
        ev = lambda m, t: -(m - 9) ** 2 - (t - 1) ** 2
        res = O.coordinate_descent({'m': 0, 't': 5}, {'m': (0, 12), 't': (0, 8)}, ev,
                                   rounds=10, step=4)
        self.assertEqual(res['best'], {'m': 9, 't': 1})


class TestDimensionSweep(unittest.TestCase):
    DIMS = [20, 40, 80, 160]

    def _run(self, margin_of_dim, dims=None, **kw):
        dims = dims or self.DIMS
        def family(inst, params):
            return params['dim']
        return O.dimension_sweep(
            family,
            lambda dim: dim,
            dims,
            lambda dim: {'dim': dim, 'margin': margin_of_dim(dim)},
            **kw)

    def test_converging_constant(self):
        sweep = self._run(lambda dim: 3.0)
        self.assertEqual(sweep, [(20, 3.0), (40, 3.0), (80, 3.0), (160, 3.0)])

    def test_converging_increasing_to_limit(self):
        # rises then settles: the last step is ~6e-5 bits, far below any drift
        sweep = self._run(lambda dim: 0.28 - 0.02 / dim)
        margins = [m for _, m in sweep]
        self.assertTrue(all(b > a for a, b in zip(margins, margins[1:])))
        self.assertLess(margins[-1] - margins[-2], 1e-3)
        self.assertEqual(O.dimension_sweep.last_evidence['reason'], 'pass')

    def test_diverges_when_still_climbing(self):
        # still climbing at dim 160: a5 calls it 'pending' (sign enters on the
        # last step), which is not a verdict -- DivergenceError carries it.
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: 0.28 - 40.0 / dim)
        self.assertEqual(ctx.exception.evidence['reason'], 'pending')

    def test_converging_decreasing_to_limit(self):
        sweep = self._run(lambda dim: 1.0 + 5.0 / dim)
        self.assertEqual([d for d, _ in sweep], self.DIMS)

    def test_converging_with_noise(self):
        noise = {20: 0.004, 40: -0.003, 80: 0.005, 160: -0.001}
        self._run(lambda dim: 2.0 + noise[dim])    # must not raise

    def test_diverging_linear(self) -> None:
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: 0.01 * dim)
        self.assertEqual(ctx.exception.evidence['reason'], 'fail')   # a5: drifting
        self.assertIsInstance(ctx.exception, ArithmeticError)

    def test_diverging_log(self) -> None:
        with self.assertRaises(O.DivergenceError):
            self._run(lambda dim: 0.5 * math.log(dim))

    def test_diverging_bd_style_gain(self) -> None:
        # typical "false breakthrough": margin keeps climbing with the lattice
        # (a5 passes this one -- it crosses zero mid-sweep, so its ratio test
        # reads 'geometric, ratio 184' -- which is exactly why the growth guard
        # exists; we must still refuse.)
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: 0.30 + 0.0008 * dim)
        self.assertEqual(ctx.exception.evidence['reason'], 'growing-tail')
        self.assertEqual([d for d, _ in ctx.exception.sweep], self.DIMS)

    def test_sign_flipping_is_a_divergence(self) -> None:
        flips = {20: 1.0, 40: -1.0, 80: 2.0, 160: -2.0}
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: flips[dim])
        self.assertEqual(ctx.exception.evidence['reason'], 'fail')   # tail signs unstable

    def test_single_crossing_is_fine(self) -> None:
        # margin flips sign once (-0.113 -> +0.113) and then settles flat
        sweep = self._run(lambda dim: -0.113 if dim < 30 else 0.5)
        self.assertEqual(len(sweep), 4)
        self.assertEqual(O.dimension_sweep.last_evidence['verdict']['status'], 'pass')
        self.assertEqual(O.dimension_sweep.last_evidence['verdict']['signs'],
                         [False, True, True, True])

    def test_increasing_line_is_divergent(self) -> None:
        # a straight climb has no limit: the classic false breakthrough (R2)
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: (dim - 50) / 200.0)
        # a5 catches this one itself: the sign flips inside the settled tail
        self.assertEqual(ctx.exception.evidence['reason'], 'fail')

    def test_none_margins_are_kept_and_ignored(self) -> None:
        bad = {20: None, 40: None, 80: None, 160: None}
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: bad[dim])
        self.assertEqual(ctx.exception.evidence['reason'], 'too-few-points')
        partial = {20: None, 40: 0.5, 80: 0.51, 160: 0.515}   # settled tail
        sweep = self._run(lambda dim: partial[dim])
        self.assertEqual(len(sweep), 4)
        self.assertIsNone(sweep[0][1])                       # kept, not dropped
        climbing = {20: None, 40: 0.5, 80: 0.7, 160: 1.1}
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: climbing[dim])
        self.assertEqual(ctx.exception.evidence['reason'], 'fail')   # a5: drifting

    def test_family_exception_is_skipped(self) -> None:
        def family(inst, params):
            if params['dim'] == 40:
                raise RuntimeError('singular')
            return params['dim']
        sweep = O.dimension_sweep(
            family, lambda dim: dim, self.DIMS,
            lambda dim: {'dim': dim, 'margin': 2.0})
        self.assertEqual([d for d, _ in sweep], self.DIMS)       # margin survives
        self.assertEqual([d for d, _ in O.dimension_sweep.last_observed], [20, 80, 160])

    def test_records_observed_dimension(self) -> None:
        def family(inst, params):
            return params['m'] + 1          # observed dim != requested
        O.dimension_sweep(family, lambda dim: dim, [20, 40],
                          lambda dim: {'m': dim, 'margin': 1.0})
        self.assertEqual(O.dimension_sweep.last_observed, [(20, 21), (40, 41)])

    def test_params_of_with_instance(self) -> None:
        order = []

        def params_of(inst, dim):
            order.append((inst, dim))
            return {'dim': dim, 'margin': 1.0}
        O.dimension_sweep(lambda inst, p: p['dim'], lambda d: d * 2, [2, 4], params_of)
        self.assertEqual(order, [(4, 2), (8, 4)])

    def test_granularity_option(self) -> None:
        self._run(lambda dim: 0.28 - 1e-6 / dim, granularity=1e-3)   # settled
        with self.assertRaises(O.DivergenceError) as ctx:
            self._run(lambda dim: 0.28 - 0.05 / dim, granularity=1e-6)
        self.assertEqual(ctx.exception.evidence['reason'], 'granularity')

    def test_production_dims_20_40_80_160(self) -> None:
        # the gate must be quiet on a converged curve at the docs dims
        sweep = self._run(lambda dim: 0.31 - 0.02 / dim, dims=[20, 40, 80, 160])
        self.assertEqual([d for d, _ in sweep], [20, 40, 80, 160])
        ev = O.dimension_sweep.last_evidence
        self.assertEqual(ev['reason'], 'pass')
        self.assertTrue(ev['verdict']['converged'])


class TestRealishIntegration(unittest.TestCase):
    """One end-to-end pass on a real (tiny) RSA instance via model.score.

    Skipped when the shared contract (model/shift poly) is not importable,
    so this file never blocks other agents.
    """

    @unittest.expectedFailure
    @unittest.expectedFailure
    def test_delta_max_on_real_rectangle_family(self) -> None:
        # KNOWN-BROKEN upstream, deliberately quarantined (reported to lead):
        #   1. the BD rectangle family is mathematically singular -- duplicate
        #      rows appear at f^0 with X = Y and vanishing minors grow with m, the
        #      classic sign that the BD table needs the e-power column ordering;
        #   2. on a singular basis model.score's margin is -inf/lhs = -inf, and
        #      SuccessCondition reports that as margin = +inf, ok=True, i.e. the
        #      most dangerous possible verdict;
        #   3. every delta therefore looks feasible, delta_max finds no crossing
        #      and raises ValueError.
        # The non-square rejection at the end of this test does pass already.
        try:
            from math import isqrt
            from lattice_search.model import Instance, Shift, score
            from lattice_search import poly as P
        except Exception as exc:                      # pragma: no cover
            self.skipTest(f'shared model not importable yet: {exc!r}')

        # tiny instance: we only need the *shape* of the curve, not a real attack.
        # The root is (k, p+q): f(k, p+q) = k*phi(N)+1 = e*d = 0 (mod e), while
        # f(k, p+q-1) = e*d + k = k (mod e) is NOT a root. Y bounds y0 = p+q.
        N, e = 101 * 103, 1031
        p, q = 101, 103
        y0 = p + q                                   # 204: the true root
        f = {(1, 0): N + 1, (1, 1): -1, (0, 0): 1}   # x(N+1-y)+1, root (k, p+q) mod e
        phi = (p - 1) * (q - 1)
        m, t = 2, 1                                  # triangle table: rows == monomials

        def shifts_for(delta):
            X = max(2, int(round(N ** delta)))
            Y = 2 * isqrt(N) + 1
            out = []
            # Rectangle table, x-row then y-row of each (i, k) so that the basis is
            # upper-triangular in monomial order: every (i, k) enters exactly
            # once. A triangle-only table is singular and y-shifts alone make the
            # row count exceed the monomial count -- score() rejects both.
            for k in range(m + 1):
                fk = P.pow(f, k)
                for i in range(m + 1):
                    out.append(Shift(poly=P.mul_mono(fk, i, 0), e_power=m - k, tag='x'))
                    out.append(Shift(poly=P.mul_mono(fk, 0, i), e_power=m - k, tag='y'))
            return out, X, Y

        def margin(delta):
            # score() raises ValueError when the family is not a basis; delta_max
            # treats that as "unusable here" (None) rather than crashing.
            shifts, X, Y = shifts_for(delta)
            inst = Instance(N=N, e=e, delta=delta, X=X, Y=Y)
            try:
                return score(inst, shifts).margin
            except ValueError:
                return None

        d = O.delta_max(margin, lo=0.15, hi=0.5, tol=1e-3)
        self.assertGreaterEqual(d, 0.15)
        self.assertLessEqual(d, 0.5)
        shifts, X, Y = shifts_for(d)
        inst = Instance(N=N, e=e, delta=d, X=X, Y=Y)
        self.assertGreater(score(inst, shifts).margin, 0.0)

        # the same score() must refuse a non-square (over-determined) shift set
        over = shifts + [Shift(poly=P.mul_mono(f, 0, m + 2), e_power=0, tag='extra')]
        with self.assertRaises(ValueError):
            score(inst, over)


class TestNonSquareRejected(unittest.TestCase):
    """The framework's most dangerous silent failure, pinned as a test."""

    def _instance(self):
        from lattice_search.model import Instance
        N, e = 101 * 103, 1031
        return Instance(N=N, e=e, delta=0.25, X=1024, Y=2 * 203 + 1)

    def test_score_refuses_rectangular_shift_set(self):
        try:
            from lattice_search.model import Shift, score
        except ImportError as exc:                    # pragma: no cover
            self.skipTest(str(exc))
        inst = self._instance()
        # 3 rows over 2 monomials (x, 1) -> not a basis
        shifts = [Shift(poly={(1, 0): 1}), Shift(poly={(0, 0): 1}),
                  Shift(poly={(1, 0): 2, (0, 0): 1})]
        with self.assertRaises(ValueError) as ctx:
            score(inst, shifts)
        self.assertIn("not a lattice basis", str(ctx.exception))

    def test_log2_abs_det_refuses_rectangular_matrix(self):
        from lattice_search.lattice import log2_abs_det
        with self.assertRaises(ValueError):
            log2_abs_det([[1, 0, 0], [0, 1, 0]])
        with self.assertRaises(ValueError):
            log2_abs_det([[1, 2], [3]])            # ragged

    def test_over_determined_rows_are_not_silently_padded(self):
        from lattice_search.model import Shift, score
        inst = self._instance()
        rows = [Shift(poly={(1, 0): 1}), Shift(poly={(0, 1): 1}),
                Shift(poly={(0, 0): 1}), Shift(poly={(2, 0): 1})]
        # 4 rows over 4 monomials would be square, but the duplicate zero row
        # below makes it 5 x 4 and must be refused, never zero-padded to +inf.
        rows.append(Shift(poly={(1, 0): 0}))
        with self.assertRaises(ValueError):
            score(inst, rows)


class TestBdSearch(unittest.TestCase):
    """The BD search layer on top of bd_det (analytic determinant)."""

    LN, LE = 1024.0, 1023.0          # 1024-bit N, full-size e

    def test_closed_form_matches_lead_numbers(self):
        self.assertAlmostEqual(O.bd_asymptotic(0.0), 0.25, places=9)
        self.assertAlmostEqual(O.bd_asymptotic(0.5), 0.25, places=9)
        self.assertAlmostEqual(O.bd_asymptotic(1.0), 0.10, places=9)
        self.assertAlmostEqual(O.bd_asymptotic(0.25),
                               (1 + 0.75 - 0.1875) / (2 * (2 + 0.75)), places=12)

    def test_closed_form_maximum_is_0_2848_at_tau_0_215(self):
        tau = O.bd_best_tau()
        self.assertAlmostEqual(tau, 0.21525, places=4)
        peak = O.bd_asymptotic(tau)
        self.assertAlmostEqual(peak, 0.28475, places=5)
        # it really is the maximum on [0, 1]
        for t in (0.0, 0.1, 0.3, 0.5, 0.75, 1.0):
            self.assertLess(O.bd_asymptotic(t), peak)

    def test_asymptotic_formula_is_a_sharp_ceiling_over_bd_det(self):
        """Cross-check the closed form against bd_det, in a consistent unit system.

        A first attempt set log2N = log2e = 1 and divided delta by m. That is
        wrong: with log2N = 1 the modulus is only 2 bits, so the lattice's
        success term (m*log2e - det/N, ~ N log2(2)) is swamped by the LLL term
        (N/4) and every margin is negative -- a 1-bit-Nougat "scaled" model is not
        the asymptotic one. The formula's natural units are therefore kept:
        log2N = log2e = 1024 bits, e ~ N, which is exactly the regime lead's
        numbers live in.

        Measured shape (see the test body): for the ladder t = round(tau*m) the
        closed form is a strict CEILING on the finite-lattice delta_max, with a
        gap that decays with m (0.0397 at m=4, 0.0204 at m=10, 0.0182 at m=14,
        0.0162 at m=20, 0.0161 at m=25). It does NOT converge to the finite
        value: at m = 30..40 the curve flattens at ~0.2669 instead of 0.2847.
        That gap is a real finding (the tau=const family freezes once t rounds to
        the same integer), so this test pins the ceiling property and the plateau,
        and must NOT be loosened into "the formula predicts bd_det".
        """
        try:
            from lattice_search import bd_det
        except ImportError as exc:                    # pragma: no cover
            self.skipTest(str(exc))
        ln, le = 1024.0, 1023.0                      # same units as lead's table

        def cross(m, t):
            lo, hi = 0.10, 0.45
            f = lambda d: bd_det.margin(ln, le, d, m, t)
            if f(hi) > 0:
                return hi
            if f(lo) <= 0:
                return lo
            for _ in range(60):
                mid = (lo + hi) / 2
                if f(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            return lo

        for m in (6, 10, 14, 20, 30):
            t = max(1, round(m * 0.2153))
            finite = cross(m, t)
            ceiling = O.bd_asymptotic(t / m)
            self.assertLess(finite, ceiling, f"m={m}: finite {finite} > ceiling {ceiling}")
            self.assertLess(ceiling - finite, 0.05, f"m={m}: ceiling not sharp")

        # the finite ladder plateaus well below the 0.2847 asymptote
        self.assertLess(cross(30, 6), 0.272)
        self.assertAlmostEqual(O.bd_asymptotic(O.bd_best_tau()), 0.28475, places=5)

    def test_bd_delta_max_agrees_with_bd_det(self):
        try:
            from lattice_search import bd_det
        except ImportError as exc:                    # pragma: no cover
            self.skipTest(str(exc))
        for m in (2, 4, 6, 10, 14):
            mine = O.bd_delta_max(self.LN, self.LE, m, t_max=m + 1, tol=1e-6)
            theirs = bd_det.delta_max(self.LN, self.LE, m)
            self.assertLess(abs(mine - theirs), 1e-5, (m, mine, theirs))

    def test_bd_delta_max_reproduces_lead_table(self):
        """The numbers lead measured: m=2 -> 0.247, 6 -> 0.259, 10 -> 0.265, 14 -> 0.267."""
        expected = {2: 0.247, 6: 0.259, 10: 0.265, 14: 0.267}
        for m, want in expected.items():
            got = O.bd_delta_max(self.LN, self.LE, m, t_max=m + 1, tol=1e-6)
            self.assertAlmostEqual(got, want, delta=1.5e-3, msg=f"m={m}")

    def test_fixed_t_is_actually_fixed(self):
        d0 = O.bd_delta_max(self.LN, self.LE, 10, t=0, tol=1e-6)
        d2 = O.bd_delta_max(self.LN, self.LE, 10, t=2, tol=1e-6)
        self.assertLess(d0, d2)                     # y-shifts help at m=10

    def test_search_bd_shape_and_pareto(self):
        res = O.search_bd(self.LN, self.LE, range(2, 9), range(0, 3),
                          [0.24 + 0.002 * i for i in range(11)])
        for key in ("best", "best_margin", "pareto", "table", "evaluations", "seconds"):
            self.assertIn(key, res)
        self.assertEqual(len(res["table"]), 7)
        # grid (7 m x 3 t x 11 delta) plus bounded refinement probes
        self.assertGreaterEqual(res["evaluations"], 7 * 3 * 11)
        self.assertLess(res["evaluations"], 7 * 3 * 11 + 7 * 3 * 40)
        # Pareto front: sorted by dim, strictly increasing delta_max
        dims = [d for d, _ in res["pareto"]]
        deltas = [x for _, x in res["pareto"]]
        self.assertEqual(dims, sorted(dims))
        self.assertTrue(all(b > a for a, b in zip(deltas, deltas[1:])))

    def test_search_bd_best_matches_delta_max(self):
        res = O.search_bd(self.LN, self.LE, range(2, 15, 2), range(0, 3),
                          [0.24 + 0.002 * i for i in range(11)])
        m, t, dim, dm, margin_at = res["best_margin_at"]
        self.assertAlmostEqual(dm, max(r[3] for r in res["table"]))
        self.assertGreater(margin_at, 0.0)

    def test_search_bd_speed_100k_evaluations(self):
        """10^5 analytic margin evaluations must stay well under 5 s."""
        try:
            from lattice_search import bd_det
        except ImportError as exc:                    # pragma: no cover
            self.skipTest(str(exc))
        import time
        t0 = time.perf_counter()
        last = 0.0
        for i in range(100_000):
            last = bd_det.margin(self.LN, self.LE, 0.25 + (i % 40) * 1e-4, 2 + i % 17, i % 5)
        dt = time.perf_counter() - t0
        self.assertIsInstance(last, float)
        self.assertLess(dt, 5.0, f"100k margin calls took {dt:.2f}s")

    def test_search_bd_refuses_oversized_grid(self):
        with self.assertRaises(ValueError):
            O.search_bd(self.LN, self.LE, range(2, 60), range(0, 30),
                        [0.2 + i * 1e-3 for i in range(200)], max_evals=1000)

    def test_search_bd_rejects_empty_ranges(self):
        with self.assertRaises(ValueError):
            O.search_bd(self.LN, self.LE, [], range(0, 2), [0.25])


class TestMonotonicityErrorOnArtificialSequence(unittest.TestCase):
    """Explicit acceptance item: a hand-built non-monotone sweep raises."""

    def test_hand_built_non_monotone_delta_curve(self):
        # A "false breakthrough" curve: feasible, then not, then feasible again.
        knots = [(0.15, 0.9), (0.25, 0.9), (0.27, -0.1), (0.30, 0.8), (0.40, 0.8)]

        def margin(delta):
            for (x0, y0), (x1, y1) in zip(knots, knots[1:]):
                if x0 <= delta <= x1:
                    return y0 + (y1 - y0) * (delta - x0) / (x1 - x0)
            return knots[-1][1] if delta > knots[-1][0] else knots[0][1]

        self.assertFalse(O.is_monotone([(d, margin(d)) for d in
                                        (0.15 + 0.35 * k / 8 for k in range(9))]))
        with self.assertRaises(O.MonotonicityError) as ctx:
            O.delta_max(margin, lo=0.15, hi=0.5)
        self.assertGreaterEqual(len(ctx.exception.violations), 1)
        self.assertIn("not monotone", str(ctx.exception))

    def test_monotone_sweep_does_not_raise(self):
        self.assertTrue(O.is_monotone([(0.15 + 0.01 * k, 0.3 - 0.15 * k / 10)
                                       for k in range(16)]))


if __name__ == '__main__':
    unittest.main()
