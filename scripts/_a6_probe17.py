import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
sh = lower_family(4, random.Random(6))
rows, monos = D._support_matrix(sh)
n = len(rows)
spans = [D._row_span(r) for r in rows]
order_cols = D._sort_columns(monos, ('x','y'))
rank = [0]*len(monos)
for pos, c in enumerate(order_cols):
    rank[c] = pos
print('rank', rank)
owner = {}
for r, (lo, hi) in enumerate(spans):
    print('row', r, 'span', (lo, hi), 'rankhi', rank[hi], 'owner has', rank[hi] in owner)
    if rank[hi] in owner:
        print('  REJECT dup pivot at pos', rank[hi]); break
    if lo != hi:
        for pos in range(rank[lo], rank[hi]):
            c = order_cols[pos]
            print('   test pos', pos, 'col', c, 'owner?', c in owner, 'val', rows[r][c])
            if c not in owner and rows[r][c]:
                print('   REJECT crosses'); break
    owner[rank[hi]] = r