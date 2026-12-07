import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import build_matrix, Shift
inst = toy_instance()
fam = crossed_family(4)
print('rows', [s.poly for s in fam])
print('tri', D.triangular_structure(fam, 'xy'))
print('report', D.g1_report(inst, fam))
M = build_matrix(inst, fam)[0]
print('shape', len(M), len(M[0]), 'det', D.exact_det_bareiss(M))
lo = lower_family(5, random.Random(2))
print('lower tri', D.triangular_structure(lo, 'xy'))
print('lower report', D.g1_report(inst, lo, order='xy')['status'])
zc = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
print('zero col tri', D.triangular_structure(zc, 'xy'))