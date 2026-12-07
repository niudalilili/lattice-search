import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix
inst = toy_instance()
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
rev = list(reversed(shifts))
print('rev tri', D.triangular_structure(rev, 'xy'))
M = build_matrix(inst, rev)[0]
print('M', M)
print('diag prod log2', __import__('math').log2(abs(D.exact_det_bareiss(M))))
print('report', D.g1_report(inst, rev, order='xy'))
good = lower_family(4, random.Random(8))
print('good tri', D.triangular_structure(good, 'xy'))
bad = list(good)
p = dict(good[2].poly)
lead = max(p)
p[lead] = p[lead] + 7
bad[2] = Shift(p, good[2].e_power)
print('bad tri', D.triangular_structure(bad, 'xy'))
print('bad analytic', D.log2_det_analytic(inst, bad, order='xy'))
print('good analytic', D.log2_det_analytic(inst, good, order='xy'))
Mb = build_matrix(inst, bad)[0]
print('bad M', Mb)