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

def upper(n, seed):
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, 0): rng.randint(1, 9)}
        for c in range(r + 1, n):
            p[(c, 0)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, 0))
    return out

print('lower 5      ', D.triangular_structure(lower(5, 11), 'xy'))
print('upper 5      ', D.triangular_structure(upper(5, 3), 'xy'))
print('upper 5 rev  ', D.triangular_structure(list(reversed(upper(5, 3))), 'xy'))
print('crossed      ', D.triangular_structure([Shift({(r, 0): 3, (r + 2, 0): 1}) for r in range(6)], 'xy'))
print('zero col     ', D.triangular_structure([Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})], 'xy'))
print('dep          ', D.triangular_structure([Shift({(0, 0): 1, (1, 0): 1}), Shift({(0, 0): 2, (1, 0): 2})], 'xy'))
print('diag         ', D.triangular_structure([Shift({(i, 0): i + 1}, i % 3) for i in range(5)], 'xy'))