import inspect
from lattice_search import det_analysis as D
src = inspect.getsource(D._lead_columns)
print(src)
print('---')
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0]]
print('falsy 6?', bool(6), 'bool 8?', bool(8))
col = [8, 6]
print('col', col)
claimed = [False, False]
live = []
for r in range(2):
    if work[r][0]:
        live.append(r)