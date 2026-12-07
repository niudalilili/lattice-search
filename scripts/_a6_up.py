from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import random
def upper(n, seed):
    rng = random.Random(seed)
    out = []
    for r in range(n):
        p = {(r, 0): rng.randint(1, 9)}
        for c in range(r + 1, n):
            p[(c, 0)] = rng.randint(-6, 6) or 1
        out.append(Shift(p, 0))
    return out
fam = upper(5, 3)
rows, monos = D._support_matrix(fam)
print('monos', monos)
print('rows', rows)
lead, zero = D._lead_columns(rows)
hasr = D._row_flags(rows)
print('lead', lead, 'has', hasr)
print('walk', D._walk_columns(rows, lead, hasr, len(monos), len(rows)))
print('rev walk', D._walk_columns(list(reversed(rows)), D._lead_columns(list(reversed(rows)))[0], D._row_flags(list(reversed(rows))), len(monos), len(rows)))