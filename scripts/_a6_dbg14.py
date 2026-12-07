import random, sys, math
from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
rng = random.Random(2)
fam = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    fam.append(Shift(p, r % 2))
p = dict(fam[2].poly)
p[(2, 0)] = 6 + 7
bad = list(fam)
bad[2] = Shift(p, fam[2].e_power)
print('bad[2]', bad[2].poly)
M = build_matrix(inst, bad)[0]
print('dense', M)
print('diag', [M[r][r] for r in range(5)])
print('analytic', D.log2_det_analytic(inst, bad, 'xy'))
print('helper cls', type(L).__name__, getattr(L, '__file__', None))
print('log2_int', L.log2_int(10086*41*41*65537))
print('numeric', L.log2_abs_det(M))
print('module id', id(L), 'func id', id(L.log2_abs_det))