import random, math
from lattice_search.model import Shift, Instance, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
from lattice_search.instance import gen_rsa

inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)

diag = [Shift({(i, 0): i + 1}, e_power=i % 3) for i in range(5)]
print('diag tri', D.triangular_structure(diag, 'xy'))
print('diag cmp', D.compare_det(inst, diag, order='xy'))

def lower(n, seed, j=0, ep=None):
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, j): rng.randint(1, 9)}
        for c in range(r):
            p[(c, j)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, (r % 2) if ep is None else ep))
    return out

lo = lower(5, 4)
print('lower tri', D.triangular_structure(lo, 'xy'))
print('lower cmp', D.compare_det(inst, lo, order='xy'))
M = build_matrix(inst, lo)[0]
print('exact det bits', abs(D.exact_det_bareiss(M)).bit_length())
print('det_analytic == bareiss', D.det_analytic(inst, lo, order='xy') == D.exact_det_bareiss(M))

crossed = [Shift({(0, 0): 1, (2, 0): 1}), Shift({(1, 0): 2, (3, 0): 3})]
print('crossed tri xy', D.triangular_structure(crossed, 'xy'))
print('crossed tri diag', D.triangular_structure(crossed, {0: 1, 1: -1}))
print('crossed cmp', D.compare_det(inst, crossed))
print('crossed report', D.g1_report(inst, crossed))
CM = build_matrix(inst, crossed)[0]
print('crossed exact det', D.exact_det_bareiss(CM))

N, sec = gen_rsa(bits=128, delta=0.28, seed=7)
print('rsa', N.N.bit_length(), N.e.bit_length(), 'inst attrs', [a for a in dir(N) if not a.startswith('_')])
print('y0 attr?', getattr(sec, 'y0', 'NONE'), 'p+q', sec.p + sec.q)
