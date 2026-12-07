import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
fam = crossed_family(4)
inst = toy_instance()
print('crossed', D.triangular_structure(fam))
print('diag ', D._history_diagnostic(fam, ('x', 'y')))
print('report', D.g1_report(inst, fam))
lo = lower_family(5, random.Random(2))
print('lower tri', D.triangular_structure(lo, 'xy'))
p = dict(lo[2].poly)
i, j = next(iter(p))
p[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(p, lo[2].e_power)
print('perturbed tri', D.triangular_structure(bad, 'xy'))
print('perturbed report', D.g1_report(inst, bad, order='xy'))
print('bad[2].poly', bad[2].poly, 'e', bad[2].e_power)
print('matrix bad', build_matrix(inst, bad)[0])