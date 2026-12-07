import sys; sys.path.insert(0,'.')
from lattice_search.optimize import _direction, _violations, _probe
d = lambda b: 1 - 2**-0.5 + 2**-0.5*(1-b**0.5) - (1-b)/4
for lo,hi in [[0.15,0.5],[0.2,0.4],[0.25,0.35],[0,0.5],[0.28,0.3],[0.2,0.3]]:
    for b in [1,0.9,0.8,0.6,0.5]:
        fn = lambda x, b=b: x - d(b)
        pts = _probe(fn, lo, hi)
        vals = [v for _, v in pts if v is not None]
        print(f'[{lo},{hi}] beta={b}: dir={_direction(vals):+d} viol={len(_violations(pts,_direction(vals)))} dmax={d(b):.4f}')
