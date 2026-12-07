import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import build_matrix, Shift
inst = toy_instance()
fam = crossed_family(4)
print('tri', D.triangular_structure(fam, 'xy'), 'gate', D.gate_g1(inst, fam))
print('a,n,d', D.compare_det(inst, fam, order='xy'))
import math
print('isnan a', math.isnan(D.compare_det(inst, fam, order='xy')[0]))
zc = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
print('zc tri', D.triangular_structure(zc, 'xy'))
print('zc default', D.triangular_structure(zc))
