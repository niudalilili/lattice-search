from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random
rng = random.Random(11)
fam = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    fam.append(Shift(p, r % 2))
rows, monos = D._support_matrix(fam)
n = len(rows)
order = ('x', 'y')
order_cols = D._sort_columns(monos, order)
dense = [[rows[r][c] for c in order_cols] for r in range(n)]
print('dense', dense)
lead, ok = D._row_masters(dense)
print('lead', lead, 'ok', ok)
claimed = [False] * n
agree = 0
for pos in range(len(monos)):
    holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
    print(' pos', pos, 'holders', holders, 'lead0', lead.get(holders[0]) if holders else None)
    if not holders:
        print('   NO HOLDERS'); break
    if len(holders) > 1:
        print('   MULTI'); break
    row = holders[0]
    if not (lead[row] == pos):
        print('   NOT LEAD'); break
    claimed[row] = True
    agree += 1
print('agree', agree, 'result', D.triangular_structure(fam, 'xy'))