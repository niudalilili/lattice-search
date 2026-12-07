import random, math
from lattice_search.model import Shift, Instance, build_matrix
from lattice_search import det_analysis as D
from lattice_search.instance import gen_rsa

inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
lo4 = []
rng = random.Random(6)
for r in range(4):
    p = {(r, 0): rng.randint(1, 9)}
    for c in range(r):
        p[(c, 0)] = rng.randint(-6, 6) or 1
    lo4.append(Shift(p, r % 2))
print('lo4 rows', [s.poly for s in lo4])
print('lo4 tri', D.triangular_structure(lo4, 'xy'))
M = build_matrix(inst, lo4)[0]
print('matrix', M)

# span-rule check
rows, monos = D._support_matrix(lo4)
print('support', rows, monos)
spans = [D._row_span(r) for r in rows]
print('spans', spans)
oc = D._sort_columns(monos, ('x','y'))
print('order_cols', oc)
rank = [0]*len(monos)
for pos, c in enumerate(oc):
    rank[c] = pos
owner = {}
bad = False
for r, (lo, hi) in enumerate(spans):
    print(' row', r, 'span', (lo, hi), 'rankhi', rank[hi])
    if rank[hi] in owner:
        print('   DUP'); bad = True; break
    if lo != hi:
        for pos in range(rank[lo], rank[hi]):
            c = oc[pos]
            print('    pos', pos, 'col', c, 'owned', c in owner, 'val', rows[r][c])
            if c not in owner and rows[r][c]:
                print('    CROSS'); bad = True; break
    if bad:
        break
    owner[rank[hi]] = r
print('owner', owner, 'bad', bad)