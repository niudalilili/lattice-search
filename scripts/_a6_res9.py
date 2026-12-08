import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import lower_family
from lattice_search import det_analysis as D
fam = lower_family(4, random.Random(8))
rows, monos = D._support_matrix(fam)
oc = D._sort_columns(monos, ('x', 'y'))
dense = []
for r in range(len(rows)):
    row = []
    for c in oc:
        row.append(rows[r][c])
    dense.append(row)
print('dense', dense)
lead, z = D._lead_columns(dense, monos, oc)
has = D._row_flags(dense)
print('lead', lead, 'has', has)
print('misfits', D._residual_misfits(dense, lead, has, oc))
print('tri', D.triangular_structure(fam, 'xy'))