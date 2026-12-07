import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
sh = lower_family(4, random.Random(6))
rows, monos = D._support_matrix(sh)
print('monos', monos)
print('rows', rows)
spans = [D._row_span(r) for r in rows]
print('spans', spans)
oc = D._sort_columns(monos, ('x', 'y'))
print('oc', oc)
dense = [[rows[r][c] for c in oc] for r in range(len(rows))]
print('dense', dense)
n = len(dense)
width = len(dense[0])
print('n', n, 'width', width)
isinstance_check = [(type(v).__name__) for v in dense[1]]
print('types', isinstance_check)
