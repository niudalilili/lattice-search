import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import toy_instance, lower_family
from lattice_search.model import Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = toy_instance()
lo = lower_family(5, random.Random(2))
p = dict(lo[2].poly)
i, j = next(iter(p))
p[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(p, lo[2].e_power)
rows, monos = build_matrix(inst, bad)
print('shape', len(rows), len(monos))
print('numeric', L.log2_abs_det(rows))
print('analytic flag', D._analytic_and_flag(inst, bad, 'xy'))
print('compare', D.compare_det(inst, bad, order='xy'))
print('compare no order', D.compare_det(inst, bad))
print('report', D.g1_report(inst, bad, order='xy'))
print('inst X', inst.X, 'Y', inst.Y, 'N', inst.N)