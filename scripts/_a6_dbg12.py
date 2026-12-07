import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import toy_instance, lower_family
from lattice_search.model import Shift, Instance
from lattice_search import det_analysis as D
inst = toy_instance()
good = lower_family(5, random.Random(2))
p = dict(good[2].poly)
i, j = next(iter(p))
p[(i, j)] += 7
bad = list(good)
bad[2] = Shift(p, good[2].e_power)
print('good report', D.g1_report(inst, good, order='xy'))
print('bad  report', D.g1_report(inst, bad, order='xy'))
print('bad  default report', D.g1_report(inst, bad))
print('bad  analytic', D.log2_det_analytic(inst, bad))
M = __import__('lattice_search.model', fromlist=['x']).build_matrix(inst, bad)[0]
print('bad  numeric', __import__('lattice_search.lattice', fromlist=['x']).log2_abs_det(M))