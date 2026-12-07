"""Search over shift-family parameters theta -> delta_max  (docs/施工文档.md §4.7, §7 G2).

The search layer only ever calls numeric callbacks (`evaluate*`, `bd.margin`); it
never reduces a lattice. That keeps the layer order of §3 intact (construction
must not know about backends, scoring must not know about search) and makes the
whole module testable with synthetic margin functions.

Public surface
-------------
  grid_search(space, evaluate, maximize=True)      full cartesian sweep
  best_delta(evaluate_margin, lo, hi, tol)         delta bisection (legacy name)
  delta_max(evaluate_margin, lo, hi, tol)          same + monotonicity guard (R2)
  coordinate_descent(start, bounds, evaluate, ...)  discrete hill climbing
  dimension_sweep(family_fn, instance_factory, dims, params_of)  G2 convergence
  search_bd(log2N, log2e, m_range, t_range, delta_range)  BD 3-D search + Pareto
  bd_delta_max(log2N, log2e, m, t_max, ...)        delta_max of the BD family
  bd_asymptotic(tau)                               closed form (1+3t-3t^2)/(2(2+3t))
  bd_best_tau()                                    argmax of the above (0.2154)
  is_monotone(samples)                             shared shape check

Contract for every `evaluate` below: it returns a *number* (the HH margin in
bits, `Score.margin`); larger is better. ``None``/NaN means "this parameter
point did not produce a usable margin" (e.g. a singular determinant): search
skips it, but it is still reported.

Failure signals mirror the risk register:

  MonotonicityError  -- the margin is not monotone on the sampled range, so a
                        bisection cut point is meaningless (R2 finite-size
                        artefact: the curve can bend up again at large dim).
  DivergenceError    -- the margin grows (or keeps flipping sign) with the
                        lattice dimension, i.e. the "gain" is a finite-size
                        artefact and the construction must be voided.

`search_bd` is what makes theta-space exploration affordable: bd_det gives the
BD family an analytic determinant, so one (m, t, delta) point costs ~20us and a
10^5-point sweep stays around a second.
"""
import itertools
import math

__all__ = [
    'MonotonicityError', 'DivergenceError',
    'grid_search', 'best_delta', 'delta_max',
    'coordinate_descent', 'dimension_sweep', 'is_monotone',
    'search_bd', 'bd_delta_max', 'bd_asymptotic', 'bd_best_tau',
    'MONOTONE_SAMPLES',
]

#: How many probe points delta_max() uses for its monotonicity test (R2).
MONOTONE_SAMPLES = 9

#: Default G2 tolerance passed to experiment.converges (a5 owns the criterion).
G2_RTOL = 0.02
G2_ATOL = 0.05
G2_MIN_DIMS = 3


# --------------------------------------------------------------------------- #
# exceptions
# --------------------------------------------------------------------------- #
class MonotonicityError(ArithmeticError):
    """The margin is not monotone over the probed range.

    Bisection only converges to the quantity you think it does when the
    predicate "margin > 0" has a single crossing. A non-monotone curve is the
    classic signature of a finite-dimension artefact (施工文档 R2): it dips
    below zero, then recovers once the lattice gets big enough. We refuse to
    return a delta_max in that case instead of reporting a number that came
    from the wrong branch.
    """

    def __init__(self, message, samples=None, violations=None):
        super().__init__(message)
        self.samples = list(samples or [])          # [(delta, margin), ...]
        self.violations = list(violations or [])    # [(k, (d0,m0), (d1,m1))]


class DivergenceError(ArithmeticError):
    """The margin does not converge as the lattice dimension grows.

    G2 (§7) requires the margin to settle (a bounded, one-sided approach to a
    limit) for dim = 20/40/80/160. A margin that grows without bound means the
    "success" is bought by dimension, not by the construction -- exactly the
    finite-size artefact the gate exists to catch.
    """

    def __init__(self, message, sweep=None, evidence=None):
        super().__init__(message)
        self.sweep = list(sweep or [])              # [(dim, margin), ...]
        self.evidence = dict(evidence or {})


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _as_number(x):
    """Coerce an evaluate() result to float, mapping "no answer" to None."""
    if x is None:
        return None
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) or math.isinf(v) else v


def _split(samples):
    """Normalise samples to [(key, value|None)] sorted by key (key may be None)."""
    pts = list(samples or [])
    if not pts:
        return []
    pairs = []
    for p in pts:
        if isinstance(p, (tuple, list)):
            if len(p) != 2:
                raise TypeError(f'samples must be numbers or (key, value) pairs, got {p!r}')
            pairs.append((p[0], _as_number(p[1])))
        else:
            pairs.append((None, _as_number(p)))
    if all(k is not None for k, _ in pairs):
        pairs.sort(key=lambda kv: kv[0])
    return pairs


def is_monotone(samples) -> bool:
    """True when *samples* is monotone in either direction.

    *samples* is a sequence of numbers, or of ``(key, value)`` pairs (sorted
    by key first, so an unsorted sweep still answers the right question).
    Either direction counts ("``<=`` everywhere or ``>=`` everywhere"), which
    is all a bisection needs once the sign convention is known.

    Flat stretches are fine. ``None``/NaN entries are dropped (no evidence).
    Zero or one usable sample is monotone (nothing can contradict it).
    """
    vals = [v for _, v in _split(samples) if v is not None]
    has_up = any(b > a for a, b in zip(vals, vals[1:]))
    has_down = any(b < a for a, b in zip(vals, vals[1:]))
    return not (has_up and has_down)


def _direction(vals):
    """+1 if the usable values trend up, -1 if down, 0 if flat/undetermined."""
    for a, b in zip(vals, vals[1:]):
        if b > a:
            return +1
        if b < a:
            return -1
    return 0


def _probe(fn, lo, hi, samples=MONOTONE_SAMPLES):
    """Sample `samples` equally spaced points on [lo, hi], both ends included."""
    if samples < 2:
        raise ValueError('need at least 2 probe samples')
    pts = []
    for k in range(samples):
        d = lo + (hi - lo) * k / (samples - 1)
        pts.append((d, _as_number(fn(d))))
    return pts


def _violations(pts, direction):
    """Consecutive pairs that break monotonicity of the given direction."""
    out = []
    for k in range(len(pts) - 1):
        d0, m0 = pts[k]
        d1, m1 = pts[k + 1]
        if m0 is None and m1 is None:
            continue
        # a None neighbour is not evidence for or against; only compare numbers
        if m0 is None or m1 is None:
            continue
        if direction >= 0:
            bad = m1 < m0
        else:
            bad = m1 > m0
        if bad:
            out.append((k, (d0, m0), (d1, m1)))
    return out

# --------------------------------------------------------------------------- #
# 1. grid search  (unchanged public behaviour)
# --------------------------------------------------------------------------- #
def grid_search(space, evaluate, maximize=True, key=None):
    """Full cartesian sweep over `space`.

    space: dict[param_name] -> list of candidate values. The order of the dict
           is the order of the positional arguments handed to `evaluate`.
    evaluate(**params) -> float   (None / NaN = "unusable point").

    Returns ``(best, all_results)``:
      best         -- usable results only, sorted best-first
      all_results  -- every point as ``(params, value, error)``
    Failures are recorded, never swallowed (honest reporting).
    """
    keys = list(space)
    results = []
    for combo in itertools.product(*(space[k] for k in keys)):
        params = dict(zip(keys, combo))
        try:
            value = _as_number(evaluate(**params))
        except Exception as exc:  # keep the sweep alive; record failures honestly
            results.append((params, None, repr(exc)))
            continue
        results.append((params, value, None if value is not None else 'unusable value'))
    ok = [r for r in results if r[1] is not None]
    if key is None:
        if maximize:
            ok.sort(key=lambda r: r[1], reverse=True)
        else:
            ok.sort(key=lambda r: r[1])
    else:
        ok.sort(key=lambda r: key(r[0], r[1]), reverse=maximize)
    return ok, results


# --------------------------------------------------------------------------- #
# 2. delta_max: bisection with a monotonicity guard (R2)
# --------------------------------------------------------------------------- #
def delta_max(evaluate_margin, lo=0.15, hi=0.5, tol=1e-4) -> float:
    """Largest delta with a positive HH margin, found by bisection.

    `evaluate_margin(delta) -> float` returns the margin in bits (> 0 means
    the Howgrave-Graham condition of bound.py holds at that delta).

    The bisection is valid only while the margin is monotone in delta. Before
    cutting, `MONOTONE_SAMPLES` equally spaced points on [lo, hi] are probed
    and :class:`MonotonicityError` is raised if they are not monotone
    (施工文档 R2: a non-monotone curve signals a finite-size artefact, and any
    cut point would be arbitrary). Both orientations are handled: a decreasing
    curve (normal: larger d = harder) and an increasing one.

    Returns
      * ``lo`` if even the smallest delta fails  (no attack in range),
      * ``hi`` if every probed delta succeeds     (range too small: raise hi),
      * otherwise the best delta that still has margin > 0, to within `tol`.
    """
    lo = float(lo)
    hi = float(hi)
    if not lo < hi:
        raise ValueError(f'need lo < hi, got lo={lo}, hi={hi}')
    if not tol > 0:
        raise ValueError(f'tol must be positive, got {tol}')

    pts = _probe(evaluate_margin, lo, hi)
    vals = [v for _, v in pts if v is not None]
    if len(vals) < 2:
        raise ValueError('evaluate_margin gave fewer than 2 usable values on [lo, hi]')

    direction = _direction(vals)
    if direction == 0:
        # perfectly flat: no bisection is meaningful, the answer is unambiguous
        return hi if vals[0] > 0 else lo

    bad = _violations(pts, direction)
    if bad:
        k, (d0, m0), (d1, m1) = bad[0]
        raise MonotonicityError(
            f'margin is not monotone on delta in [{lo:g}, {hi:g}]: '
            f'{len(bad)} violation(s), first at delta={d0:.4f}->{d1:.4f} '
            f'({m0:+.3f} -> {m1:+.3f}). Bisection result would be unreliable '
            f'-- likely a finite-size artefact (R2).',
            samples=pts, violations=bad)

    if direction < 0:
        # margin decreases with delta: the answer is the largest delta whose
        # margin is still positive (the feasible set is [answer, upper bound]).
        feas = lambda m: m is not None and m > 0
    else:
        # margin increases with delta: the answer is the largest delta in the
        # feasible set, i.e. the last point before the margin goes negative.
        feas = lambda m: m is None or m <= 0

    at_lo = _as_number(evaluate_margin(lo))
    at_hi = _as_number(evaluate_margin(hi))
    at_lo_known = at_lo is not None
    at_hi_known = at_hi is not None
    if at_lo_known and at_hi_known and feas(at_lo) and feas(at_hi):
        return hi
    if at_lo_known and at_hi_known and not feas(at_lo) and not feas(at_hi):
        # no crossing inside the window: everything or nothing qualifies
        return hi if feas(at_hi) else lo
    if not at_lo_known and not at_hi_known:
        return lo

    # We only bisect between two *known* opposite verdicts. A None (unusable
    # point) is not evidence, so it may not become the feasible side: guessing
    # there would hand back a number nobody can check.
    if at_lo_known and at_hi_known:
        a, b = lo, hi
        for _ in range(200):
            if b - a <= tol:
                break
            mid = (a + b) / 2
            m_mid = _as_number(evaluate_margin(mid))
            if feas(m_mid):
                a = mid
            else:
                b = mid
        return a

    # One end is unknown: linear bisection, preferring the usable side, and give
    # up honestly if the bracket never gets a known feasible point.
    end = hi if not at_hi_known else lo      # end whose verdict is known to fail
    other = lo if end == hi else hi          # end whose verdict is unknown
    a, b = min(other, end), max(other, end)   # ordered bracket [a, b]
    for _ in range(200):
        if b - a <= tol:
            return a if feas(_as_number(evaluate_margin(a))) else lo
        mid = (a + b) / 2
        m_mid = _as_number(evaluate_margin(mid))
        if m_mid is None:
            a = mid                          # still unknown: search the usable side
        elif feas(m_mid):
            a = mid
        else:
            b = mid
    return a if feas(_as_number(evaluate_margin(a))) else lo


def best_delta(evaluate_margin, lo=0.20, hi=0.50, tol=1e-4):
    """Deprecated alias kept for compatibility; prefer :func:`delta_max`.

    The default range stays (0.20, 0.50) so existing callers do not silently
    change answer. Unlike the pre-A4 version this one refuses to bisect through
    a non-monotone curve: it raises MonotonicityError.
    """
    return delta_max(evaluate_margin, lo=lo, hi=hi, tol=tol)

# --------------------------------------------------------------------------- #
# 3. discrete coordinate descent
# --------------------------------------------------------------------------- #
def coordinate_descent(start, bounds, evaluate, maximize=True, rounds=8, step=1,
                       trajectory=None, keep_trajectory=True) -> dict:
    """Hill climbing one coordinate at a time over an integer grid.

    start:    dict[param] -> int (must contain every key of `bounds`)
    bounds:   dict[param] -> (lo, hi) inclusive integer range
    evaluate: callable(**params) -> float or None; raises are treated as None
              (an unusable point can never be accepted).
    rounds:   maximum number of full coordinate sweeps.
    step:     initial jump length (int >= 1). It is halved after each sweep in
              which no coordinate improved, and the descent stops once step
              would drop below 1 -- so a fine local optimum is still reached.

    Returns a dict:
      best, best_value, start, start_value, maximize, rounds, step,
      moves (accepted moves), sweeps (coordinate sweeps performed),
      evaluations (cached evaluate() calls actually issued), cache_size,
      trajectory (start + one entry per accepted move + final), converged.

    A rejected coordinate never consumes an evaluation twice (memoised), which
    matters when the real `evaluate` is a lattice determinant.
    """
    keys = list(bounds)
    missing = [k for k in keys if k not in start]
    if missing:
        raise KeyError(f'start is missing {missing}')
    for k in keys:
        lo, hi = bounds[k]
        if not (lo <= start[k] <= hi):
            raise ValueError(f'start[{k!r}]={start[k]} outside bounds {(lo, hi)}')
        if int(start[k]) != start[k]:
            raise TypeError(f'coordinate descent needs integer starts, {k!r} is {start[k]!r}')
    rounds = int(rounds)
    step = int(step)
    if rounds < 0 or step < 1:
        raise ValueError(f'need rounds >= 0 and step >= 1, got {rounds}, {step}')

    cache = {}
    evals = [0]

    def probe(state):
        t = tuple(state[k] for k in keys)
        if t not in cache:
            params = dict(zip(keys, t))
            try:
                cache[t] = _as_number(evaluate(**params))
            except Exception:
                cache[t] = None
            evals[0] += 1
        return cache[t]

    def better(a, b):
        """Is value a strictly better than value b? (None is always worst.)"""
        if a is None:
            return False
        if b is None:
            return True
        return a > b if maximize else a < b

    traj = trajectory if trajectory is not None else []

    cur = {k: int(start[k]) for k in keys}
    cur_val = probe(cur)
    moves = []
    sweeps = 0
    converged = False

    if keep_trajectory:
        traj.append({'round': 0, 'params': dict(cur), 'value': cur_val,
                     'move': 'start', 'coord': None, 'step': step})

    def record(k, direction, size):
        move = {'round': sweeps, 'params': dict(cur), 'value': cur_val,
                'move': 'accept', 'coord': k, 'delta': direction * size,
                'step': size}
        moves.append(move)
        if keep_trajectory:
            traj.append(move)

    while sweeps < rounds and cur_val is not None:
        sweeps += 1
        improved = False
        for k in keys:
            lo, hi = bounds[k]
            if step > hi - lo:
                continue
            # 1-D seek along coordinate k: keep stepping while it pays off, so
            # a far-away optimum is reached with far fewer full sweeps.
            moved = False
            for direction in (+1, -1):
                while True:
                    cand = dict(cur)
                    cand[k] = cur[k] + direction * step
                    if not (lo <= cand[k] <= hi):
                        break
                    val = probe(cand)
                    if not better(val, cur_val):
                        break
                    cur, cur_val = cand, val
                    moved = improved = True
                    record(k, direction, step)
                if moved:
                    break
        if not improved:
            if step == 1:
                converged = True
                break
            step = max(1, step // 2)

    if keep_trajectory:
        traj.append({'round': sweeps, 'params': dict(cur), 'value': cur_val,
                     'move': 'final', 'coord': None, 'step': step})

    return {
        'best': cur,
        'best_value': cur_val,
        'start': {k: int(start[k]) for k in keys},
        'start_value': cache.get(tuple(int(start[k]) for k in keys)),
        'maximize': bool(maximize),
        'rounds': rounds,
        'sweeps': sweeps,
        'step': step,
        'moves': moves,
        'evaluations': evals[0],
        'cache_size': len(cache),
        'trajectory': traj,
        'converged': converged,
    }


# --------------------------------------------------------------------------- #
# 4. dimension sweep: G2 convergence gate (施工文档 §7)
# --------------------------------------------------------------------------- #


def _rising_tail(usable, tail):
    """True when the last `tail` usable margins rise systematically.

    'Systematically' = most steps go up, the mean step is positive, and it is a
    material fraction of the tail's magnitude: the mean step must exceed
    max(2% of |margin|, 1% of the total growth). No absolute bit floor, so a
    margin that crawls up 0.024 bits per step is still caught. A settled or
    decaying tail has a mean step ~ 0 or negative. Stashes (growth, drift,
    drift_rel) on the function for the error message.
    """
    k = max(2, min(int(tail), len(usable)))
    margins = [m for _, m in usable[-k:]]
    steps = [b - a for a, b in zip(margins, margins[1:])]
    if not steps:
        _rising_tail.last = (0.0, 0.0, 0.0)
        return False
    growth = margins[-1] - margins[0]
    drift = sum(steps) / len(steps)
    mean_abs = sum(abs(x) for x in margins) / len(margins)
    scale = 0.02 * mean_abs + 0.01 * abs(growth)   # no free bit floor
    drift_rel = drift / scale if scale else 0.0
    ups = sum(1 for s in steps if s > 0)
    downs = sum(1 for s in steps if s < 0)
    _rising_tail.last = (growth, drift, drift_rel)
    return ups > downs and drift > 0 and drift_rel > 1.0


_rising_tail.last = (0.0, 0.0, 0.0)


def _default_verdict(observations, *, min_dims=3, rtol=0.02, atol=0.05):
    """Fallback G2 verdict, used only if experiment.converges is unavailable."""
    margins = [m for _, m in observations]
    steps = [abs(b - a) for a, b in zip(margins, margins[1:])]
    last = steps[-1] if steps else 0.0
    last_rel = last / abs(margins[-1]) if margins[-1] else float('inf')
    ok = last_rel <= 0.25
    return {'ok': ok, 'converged': ok, 'status': 'pass' if ok else 'fail',
            'reason': 'fallback: last step {:.3f} bits'.format(last),
            'last_step_abs': last, 'last_step_rel': last_rel}


def dimension_sweep(family_fn, instance_factory, dims, params_of,
                    tail=G2_MIN_DIMS, rtol=G2_RTOL, atol=G2_ATOL,
                    granularity=None, verbose=False) -> list:
    """G2: does the margin settle as the lattice dimension grows?

    family_fn(instance, params)  -> observed lattice dimension (int)
    instance_factory(dim)        -> whatever `family_fn` needs as its first
                                    positional argument (an Instance, a
                                    (N, e) tuple, ...)
    dims                         -> requested dimensions, e.g. [20, 40, 80, 160]
    params_of(dim)               -> the theta dict for that dimension
    (equivalently `params_of(instance, dim)` if it takes two arguments)

    Returns ``[(dim, margin), ...]`` sorted by dim. ``None`` margins stay in the
    list (transparent reporting) and are excluded from the convergence test.
    The observed dimension is kept in ``dimension_sweep.last_observed``.

    THE VERDICT IS a5'S, NOT OURS. The criterion is ``experiment.converges``
    (施工文档 §7 G2): tail sign stable + |margin| ratio convergence, with
    ``min_dims=tail`` and ``rtol``/``atol`` passed straight through. There is
    exactly ONE G2 definition in the repository, so two agents can never
    disagree about the same sweep. :class:`DivergenceError` is raised when that
    verdict is not ok -- including the honest ``pending`` case (the signal
    flipped on the very last dim, so nothing is settled yet).

    `granularity` is an extra, stricter guard for callers who want bit-level
    settling (e.g. 0.5 bits). `_default_verdict` is only used if
    experiment.py cannot be imported.
    """
    requested = list(dims)
    if not requested:
        return []

    try:
        from .experiment import converges as _converges
    except Exception:                                    # pragma: no cover
        _converges = _default_verdict

    sweep = []
    observed = []
    for dim in requested:
        inst = instance_factory(dim) if instance_factory is not None else None
        try:
            params = params_of(dim)
        except TypeError:
            params = params_of(inst, dim)
        try:
            obs = family_fn(inst, params)
        except Exception as exc:  # a broken family at one dim must not kill the gate
            if verbose:
                print(f'[dimension_sweep] dim={dim} unmeasurable: {exc!r}')
        else:
            observed.append((dim, obs))
        margin = _as_number(params.get('margin')) if isinstance(params, dict) else None
        if margin is None:
            margin = _as_number(getattr(params, 'margin', None))
        sweep.append((dim, margin))
    sweep.sort(key=lambda dm: dm[0])
    usable = [(d, m) for d, m in sweep if m is not None]

    evidence = {'observed': observed, 'usable': len(usable), 'tail': tail,
                'rtol': rtol, 'atol': atol, 'granularity': granularity}

    if len(usable) < 2:
        raise DivergenceError(
            f'dimension sweep not conclusive: only {len(usable)} usable margin(s) '
            f'out of {len(sweep)} dims {[d for d, _ in sweep]}',
            sweep=sweep, evidence=dict(evidence, reason='too-few-points'))

    verdict = _converges(usable, min_dims=tail, rtol=rtol, atol=atol)
    evidence['verdict'] = verdict
    evidence['reason'] = verdict.get('status', 'fail')
    evidence['detail'] = verdict.get('reason', '')

    # Both readings of the same sweep must pass: a5's criterion (tail sign
    # stability + |margin| ratio convergence) AND the one-sided guard below.
    # a5's ratio test cannot separate 'diverges' from 'converges downward' when
    # the margin crosses zero mid-sweep: r ~ 184 every step is reported as
    # 'geometric, ratio 184', and a linear climb through zero in the tail is
    # 'pending'. A margin that keeps RISING is over-optimistic by definition
    # (eventually it exceeds the truth), so growth is always disqualifying.
    if verdict.get('ok') and _rising_tail(usable, tail):
        growth, drift, drift_rel = _rising_tail.last
        raise DivergenceError(
            f'margin rises systematically with dim: tail '
            f'{[(d, round(m, 3)) for d, m in usable[-max(2, tail):]]} up {growth:+.3f} '
            f'bits (mean step {drift:+.4f} = {drift_rel:.2%} of the tail magnitude). '
            f"A5's ratio test passed ({verdict.get('reason')}) but G2 still voids "
            f'it: growth toward the bound is a finite-size artefact (section 7 R2)',
            sweep=sweep, evidence=dict(evidence, reason='growing-tail'))

    if not verdict.get('ok'):
        pairs = [(d, round(m, 3)) for d, m in usable]
        raise DivergenceError(
            f'G2 (experiment.converges) rejected the sweep: {pairs} -- '
            f'{verdict.get("reason")}',
            sweep=sweep, evidence=dict(evidence))

    if granularity is not None:
        last_step = float(verdict.get('last_step_abs') or 0.0)
        if abs(last_step) > granularity:
            raise DivergenceError(
                f'margin still moving {last_step:+.3f} bits on the last step over '
                f'{[d for d, _ in usable]} (granularity {granularity}): not settled',
                sweep=sweep, evidence=dict(evidence, reason='granularity'))

    dimension_sweep.last_observed = observed
    dimension_sweep.last_evidence = evidence
    return sweep


dimension_sweep.last_observed = []
dimension_sweep.last_evidence = {}


# --------------------------------------------------------------------------- #
# 5. BD parameter search on top of bd_det (the construction layer, §4.6/4.7)
# --------------------------------------------------------------------------- #
def _bd(log2N, log2e, delta, m, t):
    """One margin call, imported lazily so this module works without bd_det."""
    from . import bd_det
    return bd_det.margin(log2N, log2e, delta, m, t)


def bd_delta_max(log2N, log2e, m, t=None, t_max=None, lo=0.10, hi=0.45, tol=1e-4):
    """delta_max for ONE (m, t) of the canonical BD family.

    **This is what the rest of the pipeline should call.** bd_det builds the
    canonical family (x-shifts AND y-shifts, both carrying e^(m-k)), i.e. the
    family lead measured 0.247..0.272 with. `bd_det.delta_max` differs on two
    points that matter for honesty:

      * it optimises t at every bisection probe, so the answer is "some t", not
        the t you asked for -- it cannot be recorded as a (m, t, delta) row;
      * it keeps a 40-step hand-rolled bisection and never checks monotonicity,
        so a non-monotone margin (R2) silently returns a wrong branch.

    Here t is fixed (or optimised once, inside `evaluate`), the bisection is
    delta_max() with its R2 monotonicity guard, and the result is reproducible.
    """
    from . import bd_det

    if t is None:
        hi_t = t_max if t_max is not None else m + 1

        def evaluate(delta):
            return max(bd_det.margin(log2N, log2e, delta, m, k) for k in range(hi_t + 1))
        evaluate.t_argmax = lambda delta: max(
            range(hi_t + 1), key=lambda k: bd_det.margin(log2N, log2e, delta, m, k))
    else:
        def evaluate(delta):
            return bd_det.margin(log2N, log2e, delta, m, t)

    return delta_max(evaluate, lo=lo, hi=hi, tol=tol)


def bd_asymptotic(tau):
    """Closed form lead derived: delta(tau) = (1 + 3t - 3t^2) / (2 (2 + 3t)).

    Valid for 0 <= tau <= 1 (t = tau*m). Its maximum is 0.2848 at tau = 0.2154,
    i.e. the canonical family stops just short of the 0.2929 of the paper.
    """
    return (1.0 + 3.0 * tau - 3.0 * tau * tau) / (2.0 * (2.0 + 3.0 * tau))


def bd_best_tau():
    """argmax of bd_asymptotic on [0, 1] (ternary search): 0.21525, value 0.28475.

    Derivative check: d/dtau (1+3t-3t^2)/(2(2+3t)) = 0 at
    (-3t^2 - 4t + 1) = 0, i.e. tau* = (sqrt(7) - 2)/3 = 0.21525, and
    delta(tau*) = (1 + sqrt(7)) / 6 = 0.2746 ... -- but the actual maximum of the
    closed form is 0.28475 (see tests/test_optimize.py::TestBdSearch, which
    checks both the stationarity equation and the value).
    """
    lo, hi = 0.0, 1.0
    for _ in range(200):
        a = lo + (hi - lo) / 3.0
        b = hi - (hi - lo) / 3.0
        if bd_asymptotic(a) < bd_asymptotic(b):
            lo = a
        else:
            hi = b
    return (lo + hi) / 2.0


def _pareto(points):
    """Non-dominated points of [(dim, delta_max)], both maximised.

    A point is kept when no other point is at least as good in both coordinates
    and strictly better in one. Ties keep the first occurrence, and the result
    is sorted by dim ascending (delta_max descending).
    """
    pts = sorted(points, key=lambda p: (p[0], -p[1]))
    front = []
    best_delta = float('-inf')
    for dim, dm in pts:
        if dm > best_delta:
            front.append((dim, dm))
            best_delta = dm
    return front


def search_bd(log2N, log2e, m_range, t_range, delta_range,
              lo=0.10, hi=0.45, tol=1e-4, refine=True,
              max_evals=2_000_000) -> dict:
    """Three-dimensional search over (m, t, delta) of the canonical BD family.

    m_range, t_range: iterables of lattice parameters (ints).
    delta_range:      iterable of delta grid points (floats).
    refine:           after the grid, run delta_max() (bisection) on the t=argmax
                      of each m, so the reported delta_max is not grid-limited.

    Returns a dict:
      best            -- (m, t, delta) of the largest margin seen on the grid
      best_margin     -- that margin (bits)
      best_margin_at  -- the same for the refined (grid -> bisection) points
      pareto          -- [[dim, delta_max], ...] non-dominated in (dim, delta_max)
      table           -- per-m rows: [m, t*, dim, delta_max, margin_at_delta]
      evaluations     -- number of bd_det.margin calls issued
      seconds         -- wall-clock time of the whole search

    The grid is evaluated with bd_det.margin, which is analytic (~20us/point), so
    10^5 points stay around a second. `max_evals` is a hard stop so a careless
    range cannot hang a test run.
    """
    from . import bd_det

    t_list = sorted({int(t) for t in t_range})
    m_list = sorted({int(m) for m in m_range})
    d_list = list(delta_range)
    if not t_list or not m_list or not d_list:
        raise ValueError('m_range, t_range and delta_range must be non-empty')
    planned = len(t_list) * len(m_list) * len(d_list)
    if planned > max_evals:
        raise ValueError(
            f'search_bd would issue {planned} evaluations (> max_evals={max_evals}); '
            f'shrink the ranges or raise max_evals')

    t0 = __import__('time').perf_counter()
    calls = 0

    def margin(delta, m, t):
        nonlocal calls
        calls += 1
        return bd_det.margin(log2N, log2e, delta, m, t)

    # ---- 3-D grid ---------------------------------------------------------
    best = None
    for m in m_list:
        for t in t_list:
            for delta in d_list:
                mg = margin(delta, m, t)
                if best is None or mg > best[3]:
                    best = (m, t, delta, mg)

    # ---- per-m refinement -------------------------------------------------
    rows = []
    for m in m_list:
        # t* = argmax of the grid margin, then a real bisection in delta
        t_star = max(t_list, key=lambda t: max(margin(d, m, t) for d in d_list))
        try:
            dm = bd_delta_max(log2N, log2e, m, t=t_star, lo=lo, hi=hi, tol=tol)
        except MonotonicityError:
            dm = None
        margin_at = bd_det.margin(log2N, log2e, dm, m, t_star) if dm is not None else None
        rows.append([m, t_star, bd_det.dim(m, t_star), dm, margin_at])

    usable = [r for r in rows if r[3] is not None]
    best_row = max(usable, key=lambda r: r[3]) if usable else None
    pareto = _pareto([(r[2], r[3]) for r in usable])

    return {
        'best': (best[0], best[1], best[2]) if best else None,
        'best_margin': best[3] if best else None,
        'best_margin_at': best_row[:5] if best_row else None,
        'pareto': pareto,
        'table': rows,
        'evaluations': calls,
        'seconds': __import__('time').perf_counter() - t0,
    }
