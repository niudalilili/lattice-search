import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix
inst = toy_instance()
good = lower_family(4, random.Random(8))
print('good tri', D.triangular_structure(good, 'xy'))
print('good gate', D.gate_g1(inst, good, order='xy'))
print('good report', D.g1_report(inst, good, order='xy'))
M = build_matrix(inst, good)[0]
print('M', M)
print('diag', [M[i][i] for i in range(4)])
print('det', D.exact_det_bareiss(M))
import math
print('log2 det', math.log2(abs(D.exact_det_bareiss(M))))
print('analytic', D.log2_det_analytic(inst, good, order='xy'))