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
print('rows', rows)
print('monos', monos)
oc = D._sort_columns(monos, ('x','y'))
print('order_cols', oc)
dense = [[rows[r][c] for c in oc] for r in range(len(rows))]
print('dense', dense)
lead = [D._row_span(row)[1] for row in dense]
print('lead', lead)
claimed = [False] * len(dense)
for pos, col in enumerate(oc):
    holders = [r for r in range(len(dense)) if not claimed[r] and dense[r][pos]]
    print(' pos', pos, 'holders', holders, 'lead', lead[holders[0]] if holders else None)
    if holders:
        claimed[holders[0]] = True