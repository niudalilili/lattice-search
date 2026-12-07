from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random, inspect
rng = random.Random(11)
fam = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    fam.append(Shift(p, r % 2))
rows, monos = D._support_matrix(fam)
n = len(rows)
oc = D._sort_columns(monos, ('x', 'y'))
dense = [[rows[r][c] for c in oc] for r in range(n)]
lead, ok = D._row_masters(dense)
claimed = [False] * n
state = [0, True]
D._walk_columns(dense, lead, claimed, state)
print('walk state', state, 'claimed', claimed)
print('lead', lead)
print('--- direct walk inline ---')
claimed2 = [False] * n
for pos in range(n):
    holders = [r for r in range(n) if not claimed2[r] and dense[r][pos]]
    print(pos, holders)
    if holders:
        claimed2[holders[0]] = True