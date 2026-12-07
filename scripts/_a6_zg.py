import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
rev = list(reversed(shifts))
rows, monos = D._support_matrix(rev)
order_cols = D._sort_columns(monos, ('x', 'y'))
keyed = []
for c in order_cols:
    keyed.append(monos[c])
print('keyed', keyed)
dense = []
for r in range(4):
    row = []
    for c in order_cols:
        row.append(rows[r][c])
    dense.append(row)
print('dense', dense)
lead, zero = D._lead_columns(dense, monos, order_cols)
print('lead', lead, 'zero', zero)
has = D._row_flags(dense)
print('walk', D._walk_columns(dense, lead, has, 4, 4))
print('out', [(r, keyed[lead[r]]) for r in range(4)])