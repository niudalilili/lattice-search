import random, sys
sys.path.insert(0, 'tests')
from test_det_analysis import lower_family
from lattice_search.model import Shift, Instance
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
lo = lower_family(5, random.Random(2))
print('indices', [k for k, s in enumerate(lo)])
p = dict(lo[2].poly)
i, j = next(iter(p))
print('perturbing', (i, j), 'from', p[(i, j)])
p[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(p, lo[2].e_power)
print('lo[2] poly', lo[2].poly)
print('bad[2] poly', bad[2].poly)
print('same?', lo[2].poly == bad[2].poly)
print('g1 lo', D.g1_report(inst, lo, order='xy')['analytic'])
print('g1 bad', D.g1_report(inst, bad, order='xy')['analytic'])
print('det_analytic lo', D.det_analytic(inst, lo, 'xy'))
print('det_analytic bad', D.det_analytic(inst, bad, 'xy'))