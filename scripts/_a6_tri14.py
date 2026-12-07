from lattice_search import det_analysis as D
import random
from lattice_search.model import Shift
rng = random.Random(11)
fam = []
for r in range(5):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    fam.append(Shift(p, r % 2))
rows, monos = D._support_matrix(fam)
oc = D._sort_columns(monos, ('x','y'))
dense = [[rows[r][c] for c in oc] for r in range(5)]
lead, nlead = D._lead_columns(dense)
print('lead', lead, 'nlead', nlead)
st, claimed = D._walk(dense, lead)
print('status', st, 'claimed', claimed)
print('shape', len(dense), len(dense[0]))