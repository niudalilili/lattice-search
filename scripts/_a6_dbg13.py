import random, sys, math, random as R
from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
rng = R.Random(2)
good = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    good.append(Shift(p, r % 2))
print('good', [(s.poly, s.e_power) for s in good])
M = build_matrix(inst, good)[0]
print('dense', M)
res = []
for attempt in range(6):
    k = attempt % 5
    p = dict(good[k].poly)
    key = max(p)
    p[key] = p[key] + 7
    bad = list(good)
    bad[k] = Shift(p, good[k].e_power)
    rep = D.g1_report(inst, bad, order='xy')
    res.append((k, key, rep['status'], round(rep['diff'], 6) if rep['diff'] is not None else None))
print('perturb results', res)