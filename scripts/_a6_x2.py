from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random
def lower(n, seed):
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, 0): rng.randint(1, 9)}
        for c in range(r):
            p[(c, 0)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, r % 2))
    return out
fam = lower(3, 11)
D._claimed_rows = getattr(D, '_claimed_rows', None)
claimed = [0, 0, 0]
claimed[0] = 1
rows = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
for r in range(3):
    if claimed[r] == 1:
        print('row', r, 'claimed')
print('tri', D.triangular_structure(fam, 'xy'))
rows, monos = D._support_matrix(fam)
print('rows', rows, 'monos', monos)