import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
inst = toy_instance()
p = {(0, 0): 1, (1, 0): 2}
sh = [Shift(p, 0)]
print('e_power visible?', sh[0].e_power)
rep = D.g1_report(inst, [Shift(p, 0), Shift({(0, 0): 3, (1, 0): 4}, 0)], order='xy')
print(rep)
lo = lower_family(5, random.Random(2))
pp = dict(lo[2].poly)
i, j = next(iter(pp))
pp[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(pp, lo[2].e_power)
print('perturbed report', D.g1_report(inst, bad, order='xy')['status'])