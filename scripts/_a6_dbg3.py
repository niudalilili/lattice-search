import sys, random, math
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix, Instance
inst = toy_instance()
print('--- perturbed lead coeff (n=5) ---')
good = lower_family(5, random.Random(2))
p = dict(good[2].poly)
lead = max(p)
p[lead] = p[lead] + 7
bad = list(good)
bad[2] = Shift(p, good[2].e_power)
print('good lead coeff', good[2].poly.get(lead), 'bad', p[lead])
print('good report', D.g1_report(inst, good, order='xy')['analytic'])
print('bad  report', D.g1_report(inst, bad, order='xy')['analytic'])
print('bad  numeric', D._lattice.log2_abs_det(build_matrix(inst, bad)[0]))
print('bad  M', build_matrix(inst, bad)[0])
print()
print('--- e_power +1 on row 0 ---')
g4 = lower_family(4, random.Random(6))
print('e_powers', [s.e_power for s in g4])
b4 = [Shift(s.poly, s.e_power + 1) if k == 0 else s for k, s in enumerate(g4)]
print('bad e_powers', [s.e_power for s in b4])
r = D.g1_report(inst, b4, order='xy')
print('bad report', r)