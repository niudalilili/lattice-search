from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random, inspect
print(inspect.getsource(D.triangular_structure)[-1500:])
rng = random.Random(11)
fam = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    fam.append(Shift(p, r % 2))
rows, monos = D._support_matrix(fam)
print('rows', rows)
oc = D._sort_columns(monos, ('x','y'))
dense = [[rows[r][c] for c in oc] for r in range(5)]
print('dense', dense)
print('lead', [max(i for i, v in enumerate(row) if v) for row in dense])
res = D.triangular_structure(fam, 'xy')
print('result', res)