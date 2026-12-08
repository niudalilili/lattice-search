import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix, Instance
inst = toy_instance()
good = lower_family(4, random.Random(8))
p = dict(good[2].poly)
lead = max(p)
p[lead] = p[lead] + 7
bad = list(good)
bad[2] = Shift(p, good[2].e_power)
print('good rows', [s.poly for s in good])
print('bad rows', [s.poly for s in bad])
Mg = build_matrix(inst, good)[0]
Mb = build_matrix(inst, bad)[0]
print('good M', Mg)
print('bad  M', Mb)
print('good log2det', D.log2_det_analytic(inst, good))
print('bad  log2det', D.log2_det_analytic(inst, bad))
print('bad numeric', D._lattice.log2_abs_det(Mb))
print('bad  tri', D.triangular_structure(bad))