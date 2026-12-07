import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
sh = lower_family(4, random.Random(6))
print('keys', [sorted(s.poly.items()) for s in sh])
rows, monos = D._support_matrix(sh)
print('monos', monos)
print('rows', rows)
print('spans', [D._row_span(r) for r in rows])
print('gate', D._triangularity_gate(rows, range(len(monos))))
print('tri', D.triangular_structure(sh, 'xy'))