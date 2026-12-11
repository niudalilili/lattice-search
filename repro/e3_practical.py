"""E3 -- practical small-private-exponent attack runs (docs/施工文档.md §6).

Three construction paths are exercised separately, because they are different
mathematical objects and must never be pooled:

  custom             current all-k y-shift family (both blocks carry e^(m-k))
  bd_std_restricted  candidate row set with the restricted k threshold
  rect               x-shifts only, delta -> 1/2 direction

The old names bd_canonical / bd_sublattice are aliases of custom; they no
longer denote different polynomials.

`bd_det.margin` is the analytic determinant for the all-k custom layout only.
It picks (m, t) in milliseconds, then LLL is actually run. The analytic fast
path is a search aid for ONE family, not a universal oracle.

Finding that shaped this script (measured; see the notes on every record):
the canonical family has a NEGATIVE Howgrave-Graham margin at delta >= 0.27
for every (m, t) of practical size. Its delta_max peaks near 0.269 and then
DECREASES with m (0.2674 at m=40, 0.2587 at m=80, 0.2291 at m=200), i.e. the
finite-size peak is the whole story. Consequently delta = 0.27 / 0.28 / 0.285
is not reachable by the canonical family at 1024 bits, and "d <= N^0.285 via
this family" is not satisfiable as stated. Rows are still recorded: a negative
margin IS the experimental result, not a bug.

Usage
-----
    python repro/e3_practical.py --state
    python repro/e3_practical.py --family bd_canonical --bits 1024 --delta 0.269
    python repro/e3_practical.py --sweep --bits 1024 --deltas 0.27 0.28 0.285

Every completed run is appended to notes/experiments.jsonl in the §5 schema
through lattice_search.experiment.append.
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

from lattice_search import backends, bd_det, experiment  # noqa: E402
from lattice_search import family_bd, instance as instance_mod  # noqa: E402
from lattice_search import shift as shift_mod  # noqa: E402
from lattice_search import verify  # noqa: E402
from lattice_search.model import build_matrix  # noqa: E402

__all__ = ['FAMILIES', 'run_one', 'pick_params', 'sweep', 'main', 'to_record',
           'CONDITION_FAILED', 'DEFAULT_NOTES', 'RunnerError', 'state_report']

CONDITION_FAILED = '条件不满足，预期失败'
DEFAULT_NOTES = os.path.join(_ROOT, 'notes', 'experiments.jsonl')

#: family name -> (generator, takes_t, analytic model applies)
FAMILIES = {
    'custom': (family_bd.gen_custom_all_yshift_e, True, False),
    'bd_canonical': (family_bd.gen_custom_all_yshift_e, True, True),
    'bd_sublattice': (family_bd.gen_custom_all_yshift_e, True, False),
    'bd_std_restricted': (family_bd.gen_bd_std_restricted, True, False),
    'rect': (None, False, False),        # resolved through shift.FAMILIES
}


class RunnerError(Exception):
    """A clean, user-facing failure (printed without a traceback)."""


# --------------------------------------------------------------------------- #
# parameter picking (analytic, milliseconds)
# --------------------------------------------------------------------------- #

def pick_params(log2N, log2e, delta, m_max=40, t_max=None):
    """Best (margin, m, t) for the canonical family at this delta.

    Pure bd_det arithmetic: the millisecond-scale search that makes an m sweep
    affordable. Returns the best triple even when it is negative -- that is
    itself the answer for an unreachable delta.
    """
    t_max = m_max if t_max is None else t_max
    best = (float("-inf"), 1, 0)
    for m in range(1, m_max + 1):
        for t in range(0, min(t_max, m // 2 + 2) + 1):
            mg = bd_det.margin(log2N, log2e, delta, m, t)
            if mg > best[0]:
                best = (mg, m, t)
    return best


# --------------------------------------------------------------------------- #
# one run
# --------------------------------------------------------------------------- #

def _generator(family):
    if family == "rect" and "rect" in shift_mod.FAMILIES:
        return shift_mod.FAMILIES["rect"], False, False
    if family in FAMILIES and FAMILIES[family][0] is not None:
        return FAMILIES[family]
    raise RunnerError("unknown family %r; available: %s"
                      % (family, ", ".join(sorted(FAMILIES))))


def run_one(family, bits=1024, delta=0.27, m=2, t=1, seed=None, count=8,
            do_verify=True):
    """One E3 run: instance -> shifts -> lattice -> LLL -> factors."""
    t_start = time.time()
    gen, takes_t, analytic = _generator(family)
    inst, secret = instance_mod.gen_rsa(bits=bits, delta=delta, seed=seed)

    kwargs = {"m": m}
    if takes_t:
        kwargs["t"] = t
    try:
        shifts = list(gen(inst.N, inst.e, **kwargs))
    except (ValueError, KeyError, TypeError) as exc:
        raise RunnerError("family %r refused m=%r t=%r: %s"
                          % (family, m, t, exc)) from exc
    if not shifts:
        raise RunnerError("family %r produced no shifts" % family)

    rows, monos = build_matrix(inst, shifts)
    dim = len(rows)
    notes = []

    analytic_margin = None
    if analytic:
        analytic_margin = round(bd_det.margin(inst.log2_N, inst.log2_e,
                                              delta, m, t), 3)

    margin = None
    if dim == len(monos):
        try:
            log2_det = experiment.manual_log2_abs_det(rows, monos)
            if log2_det != float("-inf"):
                from lattice_search import bound
                cond = bound.SuccessCondition(
                    dim, log2_det, inst.log2_e,
                    max((s.e_power for s in shifts), default=0))
                margin = round(cond.margin, 3)
        except Exception as exc:            # noqa: BLE001 - reported, not hidden
            notes.append("exact determinant failed: %s" % exc)
    else:
        notes.append("not a basis: %d rows vs %d monomials"
                     % (dim, len(monos)))

    if analytic and margin is not None:
        gap = margin - analytic_margin
        if abs(gap) > 2.0:
            notes.append("analytic bd_det.margin %.1f vs exact %.1f (gap %.1f): "
                         "bd_det models bd_canonical only"
                         % (analytic_margin, margin, gap))

    reduce_seconds = None
    verify_seconds = None
    lll_calls = 0
    recovered = False
    polys_zero = None
    found = None
    if do_verify and dim:
        try:
            t0 = time.time()
            vectors = verify.short_vectors(rows, count=count)
            reduce_seconds = round(time.time() - t0, 4)
            lll_calls = 1
            t0 = time.time()
            polys, _diag = verify.polys_from_vectors(inst, vectors, monos)
            verify_seconds = round(time.time() - t0, 4)
            if secret is not None:
                polys_zero = sum(1 for h in polys
                                 if verify.check_integer_root(h, secret.k,
                                                             secret.p + secret.q))
            found = verify.recover_from_vectors(inst, vectors, monos)
            recovered = found is not None
            if found is not None and found[0] * found[1] != inst.N:
                recovered = False
                found = None
                notes.append("recover_from_vectors returned a non-splitting pair")
        except Exception as exc:            # noqa: BLE001
            notes.append("verification raised %s: %s"
                         % (type(exc).__name__, exc))

    if margin is not None and margin <= 0:
        notes.append(CONDITION_FAILED)
    elif margin is None and not notes:
        notes.append(CONDITION_FAILED)

    p_bits = q_bits = None
    if recovered and found is not None:
        p_bits, q_bits = found[0].bit_length(), found[1].bit_length()

    return {
        "family": family, "m": m, "t": t, "bits": bits, "delta": delta,
        "dim": dim, "margin": margin, "analytic_margin": analytic_margin,
        "reduce_seconds": reduce_seconds, "verify_seconds": verify_seconds,
        "lll_calls": lll_calls, "recovered": recovered,
        "p_bits": p_bits, "q_bits": q_bits,
        "polys_zero_at_root": polys_zero,
        "n_polys": count,
        "wall_seconds": round(time.time() - t_start, 3),
        "notes": "; ".join(notes),
        "_instance": inst, "_secret": secret,
    }


def _public(res):
    return {k: res[k] for k in
            ("family", "m", "t", "bits", "delta", "dim", "margin",
             "reduce_seconds", "verify_seconds", "lll_calls", "wall_seconds",
             "recovered", "p_bits", "q_bits")}


# --------------------------------------------------------------------------- #
# sweep + records
# --------------------------------------------------------------------------- #

#: Which family carries e^(m-k) on its y-shift rows; the §5 schema requires this
#: for t >= 1 (it is the only field separating bd_sublattice from bd_published).
#: e3's to_record originally omitted it, so every append raised SchemaError and the
#: except below swallowed it: the sweep reported 'no records appended' with no
#: reason. That is the silent-skip failure class again -- keep this field.
Y_E_BY_FAMILY = {
    'custom': True,
    'bd_sublattice': True,
    'bd_canonical': True,
    'bd_std_restricted': True,
    'custom_all_yshift_e': True,
    'custom_all_yshift_noe': False,
    'bd_briefed': True,
    'bd_dual': True,
    'bd_published': False,
    'bd_plain': False,
}


def _record_params(res):
    params = {'m': res['m'], 't': res['t'], 'delta': res['delta']}
    params['y_e'] = Y_E_BY_FAMILY.get(res['family']) if res['t'] else None
    return params


def to_record(res):
    """Map a run onto the §5 ExperimentRecord contract."""
    inst = res["_instance"]
    margin = res["margin"] if res["margin"] is not None else res["analytic_margin"]
    return experiment.make_record(
        id="E3-%s-m%d-t%d-%db-d%04d" % (res["family"].replace("_", "-"),
                                        res["m"], res["t"], res["bits"],
                                        int(round(res["delta"] * 1000))),
        family=res["family"],
        N_bits=inst.N.bit_length(),
        e_bits=inst.e.bit_length(),
        dim=res["dim"],
        log2_det=None,
        backend=backends.available_backends()[0],
        margin_bits=None if margin is None else float(margin),
        params=_record_params(res),
        reduce_seconds=res["reduce_seconds"],
        roots_found=1 if res["recovered"] else 0,
        factor_recovered=bool(res["recovered"]),
        g1_manual_det=None,
        g2_dim_sweep=None,
        g3_root=bool(res["recovered"]),
        notes=res["notes"],
    )


def sweep(family, bits=1024, deltas=(0.27, 0.28, 0.285), m_values=(2, 4, 6),
          t=1, seed=None, notes_path=None, append_records=True, count=8):
    """Run the (delta, m) grid; append one record per completed row."""
    rows, written = [], []
    for delta in deltas:
        for m in m_values:
            try:
                res = run_one(family, bits=bits, delta=delta, m=m, t=t,
                              seed=seed, count=count)
            except RunnerError as exc:
                rows.append({"family": family, "m": m, "t": t, "bits": bits,
                             "delta": delta, "dim": None, "margin": None,
                             "analytic_margin": None, "reduce_seconds": None,
                             "recovered": False, "p_bits": None, "q_bits": None,
                             "polys_zero_at_root": None, "notes": str(exc),
                             "error": str(exc)})
                continue
            rows.append(res)
            if append_records:
                try:
                    written.append(experiment.append(
                        notes_path or DEFAULT_NOTES, to_record(res),
                        allow_duplicate_id=True))
                except Exception as exc:    # noqa: BLE001 - keep sweeping
                    res["notes"] = ((res["notes"] + "; ") if res["notes"] else "") \
                        + "record not written: %s" % exc
    return rows, written


def format_row(r):
    margin = "     n/a" if r.get("margin") is None else "%+8.2f" % r["margin"]
    an = "" if not r.get("analytic_margin") else " (analytic %+.1f)" % r["analytic_margin"]
    pz = "-" if r.get("polys_zero_at_root") is None else str(r["polys_zero_at_root"])
    if r.get("error"):
        flag = "family refused"
    elif r.get("recovered"):
        flag = "RECOVERED"
    elif r.get("margin") is not None and r["margin"] <= 0:
        flag = CONDITION_FAILED
    else:
        flag = "no root"
    dim = "  -" if r.get("dim") is None else "%3d" % r["dim"]
    return ("  d=%.3f m=%d t=%d dim=%s margin=%s%s  polys@root=%s  %s"
            % (r["delta"], r["m"], r["t"], dim, margin, an, pz, flag))


def state_report(bits=1024):
    """Where the canonical family actually reaches each delta (analytic)."""
    lN = float(bits)
    lines = ["family state at bits=%d (analytic bd_det, custom all-k layout)" % bits]
    for m in (2, 6, 10, 14, 20, 26, 40, 80):
        lines.append("  m=%-3d delta_max=%.4f" % (m, bd_det.delta_max(lN, lN, m)))
    for delta in (0.27, 0.28, 0.285):
        mg, m, t = pick_params(lN, lN, delta, m_max=30)
        if mg > 0:
            lines.append("  delta=%.3f reachable: best margin %+.2f at m=%d t=%d"
                         % (delta, mg, m, t))
        else:
            lines.append("  delta=%.3f UNREACHABLE: best margin %+.2f (m=%d t=%d)"
                         % (delta, mg, m, t))
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def _parser():
    p = argparse.ArgumentParser(
        prog='e3_practical.py',
        description='E3: practical small-d runs over the rect/BD constructions.')
    p.add_argument('--family', default='bd_canonical', choices=sorted(FAMILIES))
    p.add_argument('--bits', type=int, default=1024)
    p.add_argument('--delta', type=float, default=0.27)
    p.add_argument('--m', type=int, default=2)
    p.add_argument('--t', type=int, default=1)
    p.add_argument('--seed', type=int, default=None)
    p.add_argument('--count', type=int, default=8)
    p.add_argument('--deltas', type=float, nargs='+', default=[0.27, 0.28, 0.285])
    p.add_argument('--m-values', type=int, nargs='+', default=[2, 4, 6])
    p.add_argument('--sweep', action='store_true')
    p.add_argument('--state', action='store_true',
                   help='print the analytic reachable-delta table and exit')
    p.add_argument('--notes', default=None)
    p.add_argument('--no-record', action='store_true')
    p.add_argument('--json', action='store_true')
    return p


def main(argv=None):
    args = _parser().parse_args(argv)
    if args.state:
        print(state_report(args.bits))
        return 0

    if args.sweep:
        rows, written = sweep(args.family, bits=args.bits, deltas=args.deltas,
                              m_values=args.m_values, t=args.t, seed=args.seed,
                              notes_path=args.notes,
                              append_records=not args.no_record,
                              count=args.count)
        print("E3 sweep: family=%s bits=%d" % (args.family, args.bits))
        print()
        for r in rows:
            print(format_row(r))
        if args.json:
            for r in rows:
                print(json.dumps({k: r.get(k) for k in
                                  ("family", "m", "t", "delta", "dim", "margin",
                                   "recovered", "polys_zero_at_root")},
                                 ensure_ascii=False))
        ok = sum(1 for r in rows if r.get("recovered"))
        pos = sum(1 for r in rows if (r.get("margin") or -1) > 0)
        print()
        print("summary: %d rows, %d with margin > 0, %d recovered factors"
              % (len(rows), pos, ok))
        if written:
            print("appended %d record(s) to %s"
                  % (len(written), args.notes or DEFAULT_NOTES))
        else:
            print("no records appended")
        return 0

    try:
        res = run_one(args.family, bits=args.bits, delta=args.delta, m=args.m,
                      t=args.t, seed=args.seed, count=args.count)
    except RunnerError as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 2
    print(json.dumps(_public(res), ensure_ascii=False))
    if res["notes"]:
        print("# " + res["notes"], file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())