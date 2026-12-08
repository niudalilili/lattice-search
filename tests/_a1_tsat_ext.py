import sys, json, io, time, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from repro.e2_bd import run_one
P = os.path.join(ROOT, 'notes', 't-saturation-audit-ext.jsonl')


def done():
    s = set()
    if os.path.exists(P):
        for l in io.open(P, encoding='utf-8'):
            l = l.strip()
            if not l:
                continue
            r = json.loads(l)
            s.add((r['bits'], r['seed'], r['delta'], r['t']))
    return s


def main():
    have = done()
    t0 = time.time()
    todo = [(b, s, t, round(0.2675 + 0.0025 * i, 6))
            for b in (512,) for s in (3, 7) for t in (1, 2, 3) for i in range(11)]
    todo = [x for x in todo if (x[0], x[1], x[3], x[2]) not in have]
    print('todo', len(todo), flush=True)
    with io.open(P, 'a', encoding='utf-8') as fh:
        for bits, seed, t, d in todo:
            if time.time() - t0 > 95:
                print('batch stop %.1fs' % (time.time() - t0), flush=True)
                return 3
            s0 = time.time()
            r = run_one('bd_sublattice', bits=bits, delta=d, m=4, t=t, seed=seed)
            rec = {'bits': bits, 'seed': seed, 'm': 4, 't': t, 'delta': d,
                   'dim': r['dim'], 'margin': r['margin'],
                   'recovered': r['recovered'], 'square': r.get('square'),
                   'notes': r.get('notes', ''), 'wall': round(time.time() - s0, 3)}
            fh.write(json.dumps(rec, ensure_ascii=False) + '\n')
            fh.flush()
            print('  %db s%d t%d d=%.4f mg=%s rec=%s %.2fs'
                  % (bits, seed, t, d, rec['margin'], rec['recovered'], rec['wall']), flush=True)
    print('done %.1fs' % (time.time() - t0), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())