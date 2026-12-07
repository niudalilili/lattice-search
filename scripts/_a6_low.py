from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
def lower(n, seed):
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, 0): rng.randint(1, 9)}
        for c in range(r):
            p[(c, 0)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, r % 2))
    return out
fam = lower(5, 11)
rows, monos = D._support_matrix(fam)
print('shape', len(rows), len(monos))
print('rows', rows)
lead, nlead = D._lead_columns(rows)
print('lead', lead, 'nlead', nlead)
print('walk', D._walk(rows, lead, 5, 5))
print('tri', D.triangular_structure(fam, 'xy'))