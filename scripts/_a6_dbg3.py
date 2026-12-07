import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix
inst = toy_instance()
lo = lower_family(5, random.Random(2))
print('lower', [s.poly for s in lo])
p = dict(lo[2].poly)
i, j = next(iter(p))
p[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(p, lo[2].e_power)
print('tri py', D.triangular_structure(lo, 'xy'))
print('tri bad', D.triangular_structure(bad, 'xy'))
rep = D.g1_report(inst, bad, order='xy')
print('rep', rep)
M = build_matrix(inst, bad)[0]
import math
print('det exact', D.exact_det_bareiss(M))
print('diagprod', math.prod(M[r][r] for r in range(5)))
print('M', M)
