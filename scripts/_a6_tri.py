from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(r, 0): 3, (r + 2, 0): 1}, 0) for r in range(4)]
rows, monos = D._support_matrix(fam)
print('shape', len(rows), len(monos))
spans = [D._row_span(r) for r in rows]
print('spans', spans)
reach = [False] * len(monos)
for lo, hi in spans:
    for c in range(lo, hi + 1):
        reach[c] = True
print('reach', reach, 'all', all(reach))
oc = D._sort_columns(monos, ('x','y'))
rank = [0]*len(monos)
for pos, c in enumerate(oc):
    rank[c] = pos
owner = {}
clashes = crosses = 0
for r, (lo, hi) in enumerate(spans):
    if rank[hi] in owner:
        clashes += 1
        continue
    if lo != hi:
        for pos in range(rank[lo], rank[hi]):
            c = oc[pos]
            if c not in owner and rows[r][c]:
                crosses += 1
                break
    owner[rank[hi]] = r
print('owner', owner, 'clash', clashes, 'cross', crosses)