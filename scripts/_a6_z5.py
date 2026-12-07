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
oc = D._sort_columns(monos, ('x', 'y'))
dense = []
for r in range(4):
    row = []
    for c in oc:
        row.append(rows[r][c])
    dense.append(row)
print('dense', dense)
lead = []
for r in range(4):
    hi = D._first_nonzero_from(dense[r][::-1], 0)
    print(' row', r, 'reversed-first', hi, 'lead', 3 - hi if hi >= 0 else -1)
    lead.append(3 - hi)
has = D._row_flags(dense)
print('walk', D._walk_columns(dense, lead, has, 4, 4))