import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
fam = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
rows, monos = D._support_matrix(fam)
print('rows', rows, 'monos', monos)
print('spans', [D._row_span(r) for r in rows])
for order in [('x','y'), ('y','x')]:
    oc = D._sort_columns(monos, order)
    print('order', order, 'cols', oc)
    dense = [[rows[r][c] for c in oc] for r in range(len(rows))]
    print('  dense', dense)
    lead, z = D._lead_columns(dense, monos, oc)
    print('  lead', lead, 'zero', z)
    has = D._row_flags(dense)
    print('  walk', D._walk_columns(dense, lead, has, len(monos), len(rows)))