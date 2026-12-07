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
rows, monos = D._support_matrix(fam)
print('rows', rows)
print('tri', D.triangular_structure(fam, 'xy'))
fam5 = lower(5, 11)
rows5, _ = D._support_matrix(fam5)
print('walk3', D._walk(rows, [0, 1, 2], 3, 3))
print('walk5', D._walk(rows5, [0, 1, 2, 3, 4], 5, 5))
work = [list(r) for r in rows5]
claimed = [False] * 5
pos = 0
first = -1
second = -1
for r in range(5):
    if claimed[r]:
        continue
    if work[r][pos]:
        if first < 0:
            first = r
        else:
            if second < 0:
                second = r
print('first', first, 'second', second)