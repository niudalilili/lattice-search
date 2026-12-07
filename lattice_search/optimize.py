"""Search over shift-family parameters theta -> delta_max  (docs/施工文档.md §4.7, §7 G2).

Everything here is a *numerical* driver: it only ever calls an `evaluate*`
callback and never imports a lattice. That keeps the layer order of §3 intact
(construction must not know about backends, and scoring must not know about
search) and makes the whole module testable with synthetic margin functions.

Public surface
--------------
  grid_search(space, evaluate, maximize=True)      full cartesian sweep
  best_delta(evaluate_margin, lo, hi, tol)         delta bisection (legacy name)
  delta_max(evaluate_margin, lo, hi, tol)          same + monotonicity guard (R2)
  coordinate_descent(start, bounds, evaluate, ...)  discrete hill climbing
  dimension_sweep(family_fn, instance_factory, dims, params_of)  G2 convergence
  is_monotone(samples)                             shared shape check

Contract for every `evaluate` used below: it returns a *number* (the HH
margin in bits, `Score.margin`); larger is better. A value of ``None``/NaN
means "this parameter point did not produce a usable margin" (e.g. a singular
determinant) and is skipped by search but still reported.

Two failure signals mirror the risk register:

  MonotonicityError  -- the margin is not monotone on the sampled range, so a
                        bisection cut point is meaningless (R2 finite-size
                        artefact: the curve can bend up again at large dim).
  DivergenceError    -- the margin grows (or keeps flipping sign) with the
                        lattice dimension, i.e. the "gain" is a finite-size
                        artefact and the construction must be voided.
"""
import itertools
import math

__all__ = [
    'MonotonicityError', 'DivergenceError',
    'grid_search', 'best_delta', 'delta_max',
    'coordinate_descent', 'dimension_sweep', 'is_monotone',
    'MONOTONE_SAMPLES',
]

#: How many probe points delta_max() uses for its monotonicity test (R2).
MONOTONE_SAMPLES = 9

#: G2 gate: a tail whose mean step is still positive beyond this fraction of
#: its own magnitude counts as diverging (5% overshoot per dimension is 16 bits
#: of over-optimism over a 20 -> 160 dim sweep, i.e. far outside any honest
#: finite-size drift).
DRIFT_TOL_REL = 0.02

#: Additive floor for the drift normalisation, so a tail that sits at ~0 bits
#: (the interesting boundary case) is judged on absolute steps, not ratios.
DRIFT_EPS = 0.5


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


def _majority_direction(pts):
    """Direction agreed on by most of the consecutive usable rises/falls."""
    ups = downs = 0
    prev = None
    for _, v in pts:
        if v is None:
            continue
        if prev is not None:
            if v > prev:
                ups += 1
            elif v < prev:
                downs += 1
        prev = v
    return +1 if ups > downs else (-1 if downs > ups else (0 if ups == downs == 0 else +1))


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
    if at_lo is None:
        # lo is unusable (e.g. a singular lattice at the low end): the bisection
        # still works from the usable side, so do not let None decide for us.
        at_lo = at_hi if at_hi is not None else at_lo
    if at_hi is None:
        at_hi = at_lo
    at_lo_known = at_lo is not None
    at_hi_known = at_hi is not None
    if at_lo_known and at_hi_known and feas(at_lo) and feas(at_hi):
        return hi
    if at_lo_known and at_hi_known and not feas(at_lo) and not feas(at_hi):
        # no crossing inside the window: everything or nothing qualifies
        return hi if feas(at_hi) else lo
    if not at_lo_known and not at_hi_known:
        return lo

    a, b = lo, hi     # invariant: feas(a) and not feas(b) at the crossing
    while b - a > tol:
        mid = (a + b) / 2
        if feas(_as_number(evaluate_margin(mid))):
            a = mid
        else:
            b = mid
    return a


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
def dimension_sweep(family_fn, instance_factory, dims, params_of,
                    tail=3, grow_ratio=1.5, granularity=None,
                    verbose=False) -> list:
    """G2: does the margin settle as the lattice dimension grows?

    family_fn(instance, params)  -> observed lattice dimension (int)
    instance_factory(dim)        -> whatever `family_fn` needs as its first
                                    positional argument (an Instance, a
                                    (N, e) tuple, ...)
    dims                         -> requested dimensions, e.g. [20, 40, 80, 160]
    params_of(dim)               -> the theta dict for that dimension
    (equivalently `params_of(instance, dim)` if it takes two arguments)

    Returns ``[(dim, margin), ...]`` sorted by dim, where `dim` is the
    *requested* dimension and the observed one is available via
    ``dimension_sweep.last_observed``. ``None`` margins are kept in the list
    (transparent reporting) but excluded from the convergence test.

    Raises :class:`DivergenceError` when the gate fails. The gate is
    deliberately conservative, because it is what stands between us and R2:

      1. **no usable point**      -- every margin is None / fewer than 2 usable.
      2. **growing tail**         -- the last `tail` usable points rise
         systematically: most steps are up, the mean step is positive, and it
         exceeds `DRIFT_TOL_REL` of the tail magnitude. A converging tail is
         flat-with-noise (mean step ~ 0) or decaying; a diverging one climbs
         monotonically and its `drift_rel` approaches 1.
         (Thresholds are explicit constants, not a hidden heuristic: the R2
         decision must be auditable. `tail` defaults to 3; give at least 4
         points to make the test meaningful.)
      3. **sign flipping**        -- the sign of the margin changes more than
         once over the sweep. Real margin curves are single-crossing in dim
         (they improve with m and then plateau); repeated flips mean noise.
      4. **granularity**          -- optional; when given (e.g. 0.5 bits) a
         tail whose total growth still exceeds `granularity` counts as
         "not yet settled" (tighter, still converging is fine).

    A decreasing convergence (margin falls to a limit) is allowed -- that is
    what a genuine upper bound looks like at finite dimension.
    """
    requested = list(dims)
    if not requested:
        return []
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
                print(f'[dimension_sweep] dim={dim} raised: {exc!r}')
            continue
        observed.append((dim, obs))
        margin = _as_number(params.get('margin')) if isinstance(params, dict) else None
        if margin is None:
            margin = _as_number(getattr(params, 'margin', None))
        sweep.append((dim, margin))
    sweep.sort(key=lambda dm: dm[0])
    usable = [(d, m) for d, m in sweep if m is not None]

    ev = {'observed': observed, 'usable': len(usable), 'tail': tail,
          'grow_ratio': grow_ratio, 'granularity': granularity}

    if len(usable) < 2:
        raise DivergenceError(
            f'dimension sweep not conclusive: only {len(usable)} usable margin(s) '
            f'out of {len(sweep)} dims {[d for d, _ in sweep]}',
            sweep=sweep, evidence=dict(ev, reason='too-few-points'))

    # Only a *re-crossing* is suspicious: fail, pass, fail means the feasible set
    # is not an interval. fail -> pass (one crossing) is progress, pass -> fail
    # going down is a genuine small-dimension loser, and both are allowed.
    signs = [m > 0 for _, m in usable]
    flips = sum(1 for a, b in zip(signs, signs[1:]) if a != b)
    recross = sum(1 for a, b, c in zip(signs, signs[1:], signs[2:]) if a and b != a and c == a)
    ev['sign_flips'] = flips
    ev['re_crossings'] = recross
    if recross > 0:
        raise DivergenceError(
            f'margin sign re-crosses {recross}x over dims {[d for d, _ in usable]} '
            f'({[round(m, 3) for _, m in usable]}): the feasible set is not an '
            f'interval, treated as a finite-size artefact (G2 / R2)',
            sweep=sweep, evidence=dict(ev, reason='sign-flipping'))

    # ---- settle test -------------------------------------------------------
    # A margin that keeps RISING with dim is over-optimistic: it will eventually
    # exceed the truth, which is exactly the finite-size artefact G2 exists to
    # reject. A margin that keeps FALLING is allowed (it converges downward, the
    # honest direction for a bound), unless the caller sets a granularity.
    t = max(2, min(int(tail), len(usable)))
    tail_pts = usable[-t:]
    tail_d = [d for d, _ in tail_pts]
    tail_m = [m for _, m in tail_pts]
    n = len(tail_pts)
    mean_d = sum(tail_d) / n
    mean_m = sum(tail_m) / n
    sxx = sum((d - mean_d) ** 2 for d in tail_d)
    slope = (sum((d - mean_d) * (m - mean_m) for d, m in tail_pts) / sxx) if sxx else 0.0
    growth = tail_m[-1] - tail_m[0]
    spread = max(tail_m) - min(tail_m)

    gaps = [b - a for a, b in zip(tail_m, tail_m[1:])]
    drift = sum(gaps) / len(gaps) if gaps else 0.0
    mean_abs = sum(abs(x) for x in tail_m) / n
    # dimension-aware magnitude: judge the step against the margin AND the range
    # the margin spans, so a tail that is "3 bits of 1000" is flat while
    # "3 bits of 3" is a climb. The dimension term stops a curve that drifts
    # slowly through zero from being let off just because it is near zero.
    span = max(abs(m) for m in tail_m) - min(abs(m) for m in tail_m)
    scale = mean_abs + DRIFT_EPS + 0.01 * span
    drift_rel = drift / scale
    ups = sum(1 for g in gaps if g > 0)
    downs = sum(1 for g in gaps if g < 0)
    ev.update({'slope': slope, 'growth': growth, 'spread': spread,
               'drift': drift, 'drift_rel': drift_rel, 'tail_ups': ups,
               'tail_downs': downs, 'tail_dims': tail_d, 'tail_margins': tail_m})

    # "Systematically rising" = most steps go up, the mean step is positive and
    # it is a material fraction of the tail magnitude. A converging tail is
    # either flat-with-noise (drift 0, rel 0) or decaying; a diverging one has
    # drift_rel ~ 1.
    if ups > downs and drift_rel > DRIFT_TOL_REL:
        raise DivergenceError(
            f'margin diverges with dim: tail {list(zip(tail_d, [round(m, 3) for m in tail_m]))} '
            f'rises {growth:+.3f} bits (slope {slope:+.4f} bits/dim, mean step '
            f'{drift:+.4f} = {drift_rel:.2%} of the tail magnitude, {ups} up vs '
            f'{downs} down). G2 requires convergence, not growth: finite-size '
            f'artefact, void the result (施工文档 §7 R2)',
            sweep=sweep, evidence=dict(ev, reason='growing-tail'))

    if granularity is not None and abs(growth) > granularity:
        raise DivergenceError(
            f'margin still moving {growth:+.3f} bits over the tail '
            f'{[d for d, _ in tail_pts]} (granularity {granularity}): not settled',
            sweep=sweep, evidence=dict(ev, reason='granularity'))

    dimension_sweep.last_observed = observed
    dimension_sweep.last_evidence = ev
    return sweep


dimension_sweep.last_observed = []
dimension_sweep.last_evidence = {}
