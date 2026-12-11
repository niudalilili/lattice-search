"""E2 -- end-to-end BD/Coppersmith runner (docs/施工文档.md §6, experiment E2).

One command turns a (family, m, t, delta) request into a measured run:

    build instance -> generate shifts -> build lattice -> score (HH margin)
      -> LLL -> short vectors -> integer polynomials -> resultant -> factors

Usage
-----
    python repro/e2_bd.py --family bd_sublattice --bits 512 --delta 0.25 --m 4 --t 1
    python repro/e2_bd.py --family bd_sublattice --bits 512 --delta 0.25 --sweep

The single-run mode prints one JSON object with the documented fields plus
full stage timings (instance/build/reduce/verify/wall) and lll_calls.

Single runs do NOT modify notes/ unless --record is passed. --sweep is an
explicit batch action and appends schema-v1 records unless --no-record is set;
release experiments use scripts/run_v4.py and schema v2.

Honesty rules (why this script is more than a happy path)
--------------------------------------------------------
1. A non-positive margin is NOT a bug. It is printed as
   "条件不满足，预期失败" and recorded with factor_recovered=false. The run is a
   legitimate negative result; §7 G3 only demands an instance that resolves
   where a bound is *claimed*.

2. A positive margin that still yields no factor is reported as
   recovered=false with the reason, never massaged into a success. The HH
   margin is necessary, not sufficient: it says the short vectors are small
   enough that they *should* vanish over Z at every integer root, which also
   requires the algebraic independence of the two polynomials used.

3. The exact determinant route can reject a rank-deficient basis. The runner
   reports margin=null with a note and keeps the failed row visible.

4. An unregistered family, or a family that refuses its own parameters
   (family_rect raises for m >= 2 because it is rank deficient), is turned into
   a clear error line with exit code 2 -- never a traceback.

5. The runner does NOT redefine "recovered". It asks
   lattice_search.verify.recover_factors, which is the project's only
   verification path.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from lattice_search import backends, experiment, instance as instance_mod  # noqa: E402
from lattice_search import lattice as lattice_mod  # noqa: E402
from lattice_search import shift as shift_mod  # noqa: E402
from lattice_search import verify  # noqa: E402
from lattice_search.model import build_matrix  # noqa: E402

__all__ = ['run_one', 'sweep', 'main', 'format_row', 'CONDITION_FAILED']

#: Printed whenever margin <= 0, per the task spec.
CONDITION_FAILED = '条件不满足，预期失败'

DEFAULT_NOTES = os.environ.get(
    'LATTICE_SEARCH_NOTES', os.path.join(_ROOT, 'notes', 'experiments.jsonl'))


class RunnerError(Exception):
    """A clean, user-facing failure (shown without a traceback)."""


# --------------------------------------------------------------------------- #
# one experiment
# --------------------------------------------------------------------------- #

def make_instance(bits, delta, seed=None):
    """A deterministic instance for a given seed, else a fresh random one."""
    return instance_mod.gen_rsa(bits=bits, delta=delta, seed=seed)


def generate_shifts(family, inst, m, t):
    """Call the registered family, turning every failure into a RunnerError."""
    if family not in shift_mod.FAMILIES:
        raise RunnerError(
            'unknown family %r; available: %s'
            % (family, ', '.join(sorted(shift_mod.FAMILIES)) or '(none)'))
    fn = shift_mod.FAMILIES[family]
    params = {'m': m}
    if 't' in _accepted_params(fn):
        params['t'] = t
    try:
        return list(fn(inst.N, inst.e, **params))
    except TypeError as exc:
        raise RunnerError('family %r rejected parameters %r: %s'
                          % (family, params, exc)) from exc
    except (ValueError, KeyError) as exc:
        raise RunnerError('family %r refused m=%r t=%r: %s'
                          % (family, m, t, exc)) from exc


def _accepted_params(fn):
    """Which of (m, t) a family takes, so 'rect' (no t) is called correctly."""
    import inspect
    try:
        names = set(inspect.signature(fn).parameters)
    except (TypeError, ValueError):
        return {'m', 't'}
    return names


def score_lattice(inst, shifts, rows=None, monos=None):
    """HH margin from the exact determinant/covolume.

    Square matrices use |det|; rectangular full-row-rank matrices use the Gram
    determinant sqrt(det(M M^T)). Both are computed with exact integers.

    Returns (dim, margin or None, ok or None, note or '').
    """
    from lattice_search import bound
    from lattice_search.model import score as _score

    if rows is not None and monos is not None and len(rows) == len(monos):
        try:
            log2_det = experiment.manual_log2_abs_det(rows, monos)
            if log2_det == float('-inf'):
                return len(rows), None, None, (
                    'exact determinant is 0: the basis is singular, no margin')
            m_pow = max((s.e_power for s in shifts), default=0)
            cond = bound.SuccessCondition(len(rows), log2_det, inst.log2_e, m_pow)
            return cond.dim, cond.margin, cond.ok, ''
        except Exception as exc:        # noqa: BLE001 - fall back, then report
            exact_err = '%s: %s' % (type(exc).__name__, exc)
    else:
        exact_err = None

    try:
        sc = _score(inst, shifts)
        return sc.dim, sc.margin, sc.ok, ''
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        note = ('no HH margin: exact route failed (%s) and the float route '
                'raised %s (known lattice.log2_abs_det zero-pivot defect)'
                % (exact_err or 'not attempted', type(exc).__name__))
        return len(shifts), None, None, note


def run_one(family, bits=512, delta=0.25, m=2, t=1, seed=None, count=8,
            verify_factors=True):
    """Run one E2 experiment and return a result dict.

    The dict always carries the keys of the documented JSON line; extras
    (notes, ok, dense) exist for the sweep and the tests.
    """
    t_start = time.time()
    t0 = time.time()
    inst, secret = make_instance(bits, delta, seed)
    instance_seconds = time.time() - t0
    t0 = time.time()
    shifts = generate_shifts(family, inst, m, t)
    if not shifts:
        raise RunnerError('family %r produced no shifts for m=%r t=%r'
                          % (family, m, t))
    rows, monos = build_matrix(inst, shifts)
    basis = lattice_mod.analyze_basis(rows)
    build_seconds = time.time() - t0
    dim = len(rows)
    square = dim == len(monos)

    dim, margin, ok, note = score_lattice(inst, shifts, rows, monos)
    dim = len(rows)

    recovered = False
    reduce_seconds = None
    verify_seconds = None
    lll_calls = 0
    n_polys = 0
    recovery_stats = {}
    notes = [n for n in [note] if n]
    if not square:
        notes.append('basis is rectangular (%d rows, %d monomials): no det, '
                     'no HH margin' % (dim, len(monos)))
        margin = None
        ok = None

    if margin is not None and margin <= 0:
        notes.append(CONDITION_FAILED)
    elif margin is None:
        notes.append(CONDITION_FAILED)

    # Reduce ONCE. The reduced vectors feed conversion and recovery; a success
    # must never trigger a second LLL just to read p/q bit lengths.
    found = None
    if verify_factors and dim > 0:
        try:
            t0 = time.time()
            vectors = verify.short_vectors(rows, count=count)
            reduce_seconds = time.time() - t0
            lll_calls = 1
            t0 = time.time()
            stats = {}
            found = verify.recover_from_vectors(inst, vectors, monos, stats=stats)
            verify_seconds = time.time() - t0
            recovery_stats = dict(stats)
            n_polys = stats.get('n_polys', 0)
            recovered = found is not None
            if found is not None:
                p, q = found
                if p * q != inst.N:
                    notes.append('recover_from_vectors returned a non-splitting '
                                 'pair (bug in verify)')
                    recovered = False
                    found = None
                else:
                    notes.append('recovered %d+%d bit factors; p*q == N verified'
                                 % (p.bit_length(), q.bit_length()))
            elif margin is not None and margin > 0:
                notes.append('margin > 0 but no factor: HH vanishing is not '
                             'sufficient for algebraic independence/recovery')
        except Exception as exc:            # noqa: BLE001 - reported, not hidden
            verify_seconds = time.time() - t0 if 't0' in locals() else None
            notes.append('verification raised %s: %s' % (type(exc).__name__, exc))

    p_bits = q_bits = None
    if recovered and found is not None:
        p_bits = found[0].bit_length()
        q_bits = found[1].bit_length()

    return {
        'family': family,
        'm': m,
        't': t,
        'bits': bits,
        'delta': delta,
        'dim': dim,
        'margin': None if margin is None else round(float(margin), 3),
        'reduce_seconds': None if reduce_seconds is None else round(reduce_seconds, 4),
        'recovered': recovered,
        'p_bits': p_bits,
        'q_bits': q_bits,
        # ---- extras (not part of the documented one-line JSON) ----
        'ok': ok,
        'square': square,
        'monomials': len(monos),
        'n_shifts': len(shifts),
        'seed': seed,
        'rows': basis.rows,
        'cols': basis.cols,
        'rank': basis.rank,
        'kind': basis.kind,
        'det_kind': basis.det_kind,
        'log2_det': basis.log2_det,
        'instance_seconds': round(instance_seconds, 4),
        'build_seconds': round(build_seconds, 4),
        'verify_seconds': None if verify_seconds is None else round(verify_seconds, 4),
        'wall_seconds': round(time.time() - t_start, 3),
        'lll_calls': lll_calls,
        'n_polys': n_polys,
        'recovery_stats': recovery_stats,
        'notes': '; '.join(notes),
        '_instance': inst,
        '_shifts': shifts,
        '_secret': secret,
        '_found': found if recovered else None,
    }


def _public(result):
    """Public JSON line, including the full timing split and LLL call count."""
    return {k: result[k] for k in
            ('family', 'm', 't', 'bits', 'delta', 'dim', 'margin',
             'reduce_seconds', 'instance_seconds', 'build_seconds',
             'verify_seconds', 'wall_seconds', 'lll_calls', 'n_polys',
             'recovered', 'p_bits', 'q_bits')}


# --------------------------------------------------------------------------- #
# sweep
# --------------------------------------------------------------------------- #

def sweep(family, bits=512, delta=0.25, m_range=range(2, 9), t=1, seed=None,
          notes_path=None, append_records=True):
    """Sweep m and, for every row that has a legitimate margin, record it.

    Returns (rows, written_paths). Each row is the dict from run_one plus
    'error' when the family refused that m.
    """
    rows = []
    written = []
    for m in m_range:
        try:
            res = run_one(family, bits=bits, delta=delta, m=m, t=t, seed=seed)
        except RunnerError as exc:
            rows.append({'family': family, 'm': m, 't': t, 'bits': bits,
                         'delta': delta, 'dim': None, 'margin': None,
                         'reduce_seconds': None, 'recovered': False,
                         'p_bits': None, 'q_bits': None,
                         'error': str(exc), 'notes': str(exc)})
            continue
        rows.append(res)
        if append_records and res['margin'] is not None:
            path = notes_path or DEFAULT_NOTES
            try:
                rec = to_record(res, family)
                written.append(experiment.append(
                    path, rec, allow_duplicate_id=True))
            except Exception as exc:        # noqa: BLE001 - keep sweeping
                res['notes'] = (res['notes'] + '; ' if res['notes'] else '') + \
                    'record not written: %s' % exc
    return rows, written


#: Which BD family the runner is actually building. After 2026-12-08 the default
#: `bd_sublattice` is the corrected family (x_e=True, y_e=True) and the no-e
#: variant is registered as `bd_published`. Anything else emits no y-shift row,
#: so the flag is not a semantic claim for it -- but §5 still wants the key.
Y_E_BY_FAMILY = {
    "bd_sublattice": True,
    "bd_published": False,
    "rect": False,
    "family_rect": False,
}


def _record_params(res):
    t = int(res["t"])
    params = {"m": res["m"], "t": res["t"], "delta": res["delta"]}
    if t == 0:
        params["y_e"] = None          # no y-shift row exists: irrelevant
    else:
        params["y_e"] = Y_E_BY_FAMILY.get(res["family"], False)
    return params



def to_record(res, family):
    """Map a run_one result onto the §5 ExperimentRecord contract."""
    inst = res['_instance']
    sc_ok = res['margin'] is not None and res['margin'] > 0
    return experiment.make_record(
        id='E2-%s-m%d-t%d-%db-d%04d' % (family.replace('_', '-'), res['m'],
                                        res['t'], res['bits'],
                                        int(round(res['delta'] * 1000))),
        family=family,
        N_bits=inst.N.bit_length(),
        e_bits=inst.e.bit_length(),
        dim=res['dim'],
        log2_det=None,
        backend=backends.available_backends()[0],
        margin_bits=None if res['margin'] is None else float(res['margin']),
        # y_e is mandatory in the §5 record: true/false whenever t >= 1 (the only
        # field separating the corrected bd_sublattice family from bd_published),
        # null for t = 0 where no y-shift row exists.
        params=_record_params(res),
        reduce_seconds=res['reduce_seconds'],
        roots_found=1 if res['recovered'] else 0,
        factor_recovered=bool(res['recovered']),
        g1_manual_det=None,
        g2_dim_sweep=None,
        g3_root=bool(res['recovered']),
        notes=res['notes'] or ('margin ok' if sc_ok else ''),
    )


def format_row(res):
    """One fixed-width table line."""
    margin = '     n/a' if res['margin'] is None else '%+8.2f' % res['margin']
    dim = '  -' if res['dim'] is None else '%3d' % res['dim']
    rec = 'yes' if res['recovered'] else 'no '
    if res['margin'] is not None and res['margin'] <= 0:
        flag = CONDITION_FAILED
    elif res['dim'] is None:
        flag = 'family refused'
    elif res['recovered']:
        flag = 'recovered'
    else:
        flag = 'margin ok, no root'
    return '  m=%d t=%d  dim=%s  margin=%s  recovered=%s  %s' % (
        res['m'], res['t'], dim, margin, rec, flag)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def _build_parser():
    p = argparse.ArgumentParser(
        prog='e2_bd.py',
        description='E2 end-to-end runner: shifts -> lattice -> LLL -> factors.')
    p.add_argument('--family', default='bd_sublattice',
                   help='registered shift family (default: bd_sublattice)')
    p.add_argument('--bits', type=int, default=512)
    p.add_argument('--delta', type=float, default=0.25)
    p.add_argument('--m', type=int, default=2)
    p.add_argument('--t', type=int, default=1)
    p.add_argument('--seed', type=int, default=None,
                   help='fix the instance; omit for a fresh random one')
    p.add_argument('--count', type=int, default=8,
                   help='short vectors fed to verification')
    p.add_argument('--sweep', action='store_true', help='sweep m=2..8')
    p.add_argument('--m-max', type=int, default=8, help='last m in --sweep')
    p.add_argument('--notes', default=None, help='experiments.jsonl path')
    p.add_argument('--record', action='store_true',
                   help='append this single run to the notes file (opt-in)')
    p.add_argument('--no-record', action='store_true',
                   help='deprecated no-op; single runs are no-record by default')
    p.add_argument('--list-families', action='store_true')
    p.add_argument('--json', action='store_true',
                   help='sweep: also emit the rows as JSON lines')
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)

    if args.list_families:
        names = sorted(shift_mod.FAMILIES)
        print('registered families: %s' % (', '.join(names) or '(none)'))
        return 0

    if args.sweep:
        rows, written = sweep(args.family, bits=args.bits, delta=args.delta,
                              m_range=range(2, args.m_max + 1), t=args.t,
                              seed=args.seed, notes_path=args.notes,
                              append_records=not args.no_record)
        print('E2 sweep: family=%s bits=%d delta=%s t=%d'
              % (args.family, args.bits, args.delta, args.t))
        print()
        for res in rows:
            print(format_row(res))
        if args.json:
            for res in rows:
                print(json.dumps({k: res.get(k) for k in
                                  ('family', 'm', 't', 'dim', 'margin',
                                   'recovered', 'notes')}, ensure_ascii=False))
        ok = sum(1 for r in rows if r['recovered'])
        pos = sum(1 for r in rows if r['margin'] is not None and r['margin'] > 0)
        print()
        print('summary: %d rows, %d with margin > 0, %d recovered factors'
              % (len(rows), pos, ok))
        if written:
            print('appended %d record(s) to %s' % (len(written),
                                                   args.notes or DEFAULT_NOTES))
        else:
            print('no records appended')
        return 0

    try:
        res = run_one(args.family, bits=args.bits, delta=args.delta, m=args.m,
                      t=args.t, seed=args.seed, count=args.count)
    except RunnerError as exc:
        print('error: %s' % exc, file=sys.stderr)
        return 2
    print(json.dumps(_public(res), ensure_ascii=False))
    if res['notes']:
        print('# ' + res['notes'], file=sys.stderr)
    # Recording is opt-in for a single run. Sweeps are intentional batch jobs
    # and keep their own --no-record switch.
    if args.record and not args.no_record:
        path = args.notes or DEFAULT_NOTES
        if res['margin'] is None:
            print('# not recorded: no HH margin for this basis', file=sys.stderr)
        else:
            try:
                experiment.append(path, to_record(res, args.family),
                                  allow_duplicate_id=True)
                print('appended 1 record to %s' % path, file=sys.stderr)
            except Exception as exc:    # noqa: BLE001 - never hide the run itself
                print('# record not written: %s: %s'
                      % (type(exc).__name__, exc), file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
