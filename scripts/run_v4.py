"""Generate release-grade v4 experiments from fixed protocols.

Examples:
    python scripts/run_v4.py --suite headline
    python scripts/run_v4.py --suite benchmark
    python scripts/run_v4.py --suite boundary
    python scripts/run_v4.py --suite hm_geometry

The suite names and parameters are deliberately fixed here, so a result table
cannot silently change shape between runs. Every attack record goes through
schema-v2 validation and contains the actual p*q==N receipt.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime, timezone

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _ROOT)

from lattice_search import release_records as rr  # noqa: E402
from repro import e2_bd  # noqa: E402


def code_revision():
    try:
        head = subprocess.check_output(
            ['git', 'rev-parse', '--short', 'HEAD'], cwd=_ROOT,
            text=True).strip()
        dirty = subprocess.check_output(
            ['git', 'status', '--porcelain'], cwd=_ROOT, text=True).strip()
    except Exception:
        return 'unknown'
    return head + ('-dirty' if dirty else '')


def record_from_run(res, commit, *, run_id, level='L1', notes=''):
    inst = res['_instance']
    found = res.get('_found')
    recovered = bool(res['recovered'] and found)
    p_bits = found[0].bit_length() if found else None
    q_bits = found[1].bit_length() if found else None
    stats = res.get('recovery_stats') or {}
    status = ('success' if recovered else
              ('expected_failure' if res.get('margin') is not None and
               res['margin'] <= 0 else 'failure'))
    return rr.make_record(
        id=run_id,
        code_commit=commit,
        claim_level=level,
        family=res['family'],
        params={'m': res['m'], 't': res['t'], 'delta': res['delta'],
                'bits': res['bits']},
        instance={'N_bits': inst.N.bit_length(), 'e_bits': inst.e.bit_length(),
                  'seed': res.get('seed'), 'generator': 'instance.gen_rsa'},
        lattice={'rows': res['rows'], 'cols': res['cols'],
                 'rank': res['rank'], 'kind': res['kind'],
                 'det_kind': res['det_kind'],
                 'log2_det': (None if res['log2_det'] == float('-inf')
                              else res['log2_det']),
                 'backend': 'flint'},
        condition={'margin_bits': res['margin'],
                   'dimension_used': res['dim'],
                   'ok': res['ok']},
        run={'instance_seconds': res['instance_seconds'],
             'build_seconds': res['build_seconds'],
             'reduce_seconds': res['reduce_seconds'],
             'verify_seconds': res['verify_seconds'],
             'wall_seconds': res['wall_seconds'],
             'lll_calls': res['lll_calls']},
        recovery={'recovered': recovered,
                  'route': stats.get('route'),
                  'p_times_q_equals_N': bool(
                      recovered and found[0] * found[1] == inst.N),
                  'p_bits': p_bits, 'q_bits': q_bits},
        gates={'g1': 'not_run', 'g2': 'not_applicable',
               'g3': recovered, 'g4_claim_trace': True},
        status=status,
        notes=notes or res.get('notes', ''),
    )


def append_or_skip(path, rec):
    try:
        rr.append_record(path, rec)
        return True
    except rr.RecordError as exc:
        if 'duplicate id' in str(exc):
            print(f'  skip existing {rec["id"]}')
            return False
        raise


def _id(res, suffix=''):
    return ('E2-%s-m%d-t%d-%db-d%04d-s%s%s' % (
        res['family'].replace('_', '-'), res['m'], res['t'], res['bits'],
        int(round(res['delta'] * 1000)), res['seed'], suffix))


def run_headline(path, commit):
    made = 0
    for seed in (1, 5, 11, 2024):
        print(f'[headline] seed={seed}')
        res = e2_bd.run_one('custom_all_yshift_e', bits=1024, delta=0.265,
                            m=4, t=1, seed=seed)
        rec = record_from_run(res, commit, run_id=_id(res))
        made += append_or_skip(path, rec)
    return made


def run_benchmark(path, commit, repeats=5):
    made = 0
    for i in range(repeats):
        print(f'[benchmark] repeat={i + 1}/{repeats}')
        res = e2_bd.run_one('custom_all_yshift_e', bits=1024, delta=0.265,
                            m=4, t=1, seed=5)
        rec = record_from_run(res, commit, run_id=_id(res, f'-r{i + 1}'),
                              notes='timing replicate; not an independent seed')
        made += append_or_skip(path, rec)
    return made


def run_boundary(path, commit):
    made = 0
    seeds = (1, 5, 11, 2024, 42)
    for m in (3, 4, 5):
        for t in (0, 1):
            for delta in (0.245, 0.250, 0.260, 0.265, 0.267):
                for seed in seeds:
                    print(f'[boundary] m={m} t={t} d={delta} seed={seed}')
                    res = e2_bd.run_one(
                        'custom_all_yshift_e', bits=512, delta=delta,
                        m=m, t=t, seed=seed)
                    rec = record_from_run(res, commit, run_id=_id(res))
                    made += append_or_skip(path, rec)
    return made


def run_hm_geometry(out):
    from lattice_search import family_hm, hm_unravelled, instance, lattice, model
    inst, _ = instance.gen_rsa(bits=512, delta=0.26, seed=0)
    rows = []
    for m in (2, 3, 4):
        sh = family_hm.gen_expanded(inst.N, inst.e, m)
        M, _monos = model.build_matrix(inst, sh)
        info = lattice.analyze_basis(M)
        rows.append({'variant': 'hm_xy_expanded', 'm': m,
                     'rows': info.rows, 'cols': info.cols,
                     'rank': info.rank, 'kind': info.kind,
                     'det_kind': info.det_kind})
    for m in (1, 2, 3):
        c = hm_unravelled.census(inst.N, inst.e, m, 1, inst.X, inst.Y)
        rows.append({'variant': 'hm_uxy_formal', 'm': m,
                     'rows': c['rows'], 'cols': c['cols'],
                     'rank': c['rank'], 'kind': c['kind'],
                     'det_kind': c['det_kind']})
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, 'w', encoding='utf-8', newline='\n') as fh:
        for row in rows:
            fh.write(json.dumps(row, ensure_ascii=False,
                                separators=(',', ':')) + '\n')
    return len(rows)


def run_sublattice(out):
    from lattice_search import ilp, instance
    from lattice_search.bd_det import dim as bd_dim
    inst, _ = instance.gen_rsa(bits=64, delta=0.25, seed=1)
    rows = []
    for m in (2, 3, 4):
        for t in (0, 1):
            dim = bd_dim(m, t)
            ranks = sorted({2, min(5, dim), dim})
            for rank in ranks:
                res = ilp.ilp_shift_selection(
                    inst, m, t, max_evaluations=5_000, target_rank=rank)
                rows.append({
                    'm': m, 't': t, 'rows': res['dim'],
                    'target_rank': rank,
                    'full_kind': res['full_kind'],
                    'best_kind': res['best_kind'],
                    'best_size': len(res['selection']),
                    'best_rank': res['best_rank'],
                    'full_margin': res['full_margin'],
                    'best_margin': res['best_margin'],
                    'full_is_optimal': res['full_is_optimal'],
                    'complete': res['stats']['complete'],
                    'reason': res['stats']['reason'],
                })
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, 'w', encoding='utf-8', newline='\n') as fh:
        for row in rows:
            fh.write(json.dumps(row, ensure_ascii=False,
                                separators=(',', ':')) + '\n')
    return len(rows)


def run_info(path, commit):
    """Exact-point test of the analytic '25 bits -> 0.2929' estimate."""
    import time
    from lattice_search import instance, partial
    made = 0
    for kb in (20, 24, 25, 26, 32):
        for seed in (1, 5, 11, 2024, 42):
            t0 = time.time()
            inst, sec = instance.gen_rsa(bits=512, delta=0.2929, seed=seed)
            factors, info = partial.attack_partial(
                inst, kb, m=4, t=1, y0=sec.y0)
            wall = round(time.time() - t0, 4)
            dim = info.get('dim') or 0
            recovered = factors is not None
            rec = rr.make_record(
                id=f'INFO-kb{kb}-512b-d2929-s{seed}',
                code_commit=commit,
                claim_level='L1',
                family='partial_info',
                params={'known_bits': kb, 'delta': 0.2929, 'm': 4, 't': 1,
                        'bits': 512},
                instance={'N_bits': inst.N.bit_length(),
                          'e_bits': inst.e.bit_length(), 'seed': seed,
                          'generator': 'instance.gen_rsa'},
                lattice={'rows': dim, 'cols': dim, 'rank': dim,
                         'kind': 'square_full' if info.get('square') else
                                 'rank_deficient',
                         'det_kind': 'det' if info.get('square') else 'none',
                         'log2_det': info.get('log2_det'),
                         'backend': 'flint'},
                condition={'margin_bits': None, 'dimension_used': dim,
                           'ok': None},
                run={'instance_seconds': None, 'build_seconds': None,
                     'reduce_seconds': None, 'verify_seconds': None,
                     'wall_seconds': wall, 'lll_calls': 1},
                recovery={'recovered': recovered,
                          'route': 'partial_info' if recovered else None,
                          'p_times_q_equals_N': bool(
                              recovered and factors[0] * factors[1] == inst.N),
                          'p_bits': factors[0].bit_length() if recovered else None,
                          'q_bits': factors[1].bit_length() if recovered else None},
                gates={'g1': 'not_run', 'g2': 'not_applicable',
                       'g3': recovered, 'g4_claim_trace': True},
                status='success' if recovered else 'failure',
                notes=f'known_bits={kb}; z_bits={info.get("z_bits")}',
            )
            made += append_or_skip(path, rec)
    return made


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--suite', required=True,
                    choices=('headline', 'benchmark', 'boundary',
                             'hm_geometry', 'sublattice', 'info'))
    ap.add_argument('--out', default=os.path.join(
        _ROOT, 'notes', 'release', 'v4', 'experiments.jsonl'))
    ap.add_argument('--geometry-out', default=os.path.join(
        _ROOT, 'notes', 'release', 'v4', 'hm_geometry.jsonl'))
    ap.add_argument('--sublattice-out', default=os.path.join(
        _ROOT, 'notes', 'release', 'v4', 'sublattice_search.jsonl'))
    ap.add_argument('--info-out', default=os.path.join(
        _ROOT, 'notes', 'release', 'v4', 'info_delta.jsonl'))
    args = ap.parse_args(argv)
    commit = code_revision()

    if args.suite == 'hm_geometry':
        n = run_hm_geometry(args.geometry_out)
        print(f'wrote {n} geometry rows to {args.geometry_out}')
        return 0
    if args.suite == 'sublattice':
        n = run_sublattice(args.sublattice_out)
        print(f'wrote {n} search rows to {args.sublattice_out}')
        return 0
    if args.suite == 'info':
        made = run_info(args.info_out, commit)
        rows, errors = rr.check_file(args.info_out, unique=True,
                                     require_commit=True)
        print(f'appended {made}; file has {len(rows)}; errors={len(errors)}')
        for err in errors[:10]:
            print('  ' + err)
        return 1 if errors else 0

    if args.suite == 'headline':
        made = run_headline(args.out, commit)
    elif args.suite == 'benchmark':
        made = run_benchmark(args.out, commit)
    else:
        made = run_boundary(args.out, commit)
    rows, errors = rr.check_file(args.out, unique=True, require_commit=True)
    print(f'appended {made}; file has {len(rows)} records; errors={len(errors)}')
    for err in errors[:10]:
        print('  ' + err)
    return 1 if errors else 0


if __name__ == '__main__':
    raise SystemExit(main())
