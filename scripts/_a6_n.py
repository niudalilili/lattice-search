from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
def lower(n, seed):
    import random
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, 0): rng.randint(1, 9)}
        for c in range(r):
            p[(c, 0)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, r % 2))
    return out
import inspect
print(inspect.getsource(D._live_candidates))
fam = lower(3, 11)
print('fam', [s.poly for s in fam])
rows, monos = D._support_matrix(fam)
print('rows', rows, 'monos', monos)
print('tri', D.triangular_structure(fam, 'xy'))