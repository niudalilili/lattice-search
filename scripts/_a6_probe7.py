import sys, random, time
sys.path.insert(0, 'tests')
from test_det_analysis import *
t0 = time.perf_counter()
sh = lower_family(4, random.Random(6))
print('rows', len(sh))
rows, monos = det._support_matrix(sh)
print('matrix dims', len(rows), 'x', len(monos), 'monos', monos)
for r in rows:
    print(' ', r)
spans = [det._row_span(r) for r in rows]
print('spans', spans)
oc = det._sort_columns(monos, ('x','y'))
print('order_cols', oc)
dense = [[rows[r][c] for c in oc] for r in range(len(rows))]
print('dense', dense)
print('pivots', det._minimal_pivot_echelon(dense))
print('elapsed', time.perf_counter() - t0)
time.sleep(1)
print('after sleep', det._minimal_pivot_echelon(dense))
