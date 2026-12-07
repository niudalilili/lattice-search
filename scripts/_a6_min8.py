from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._walk)
print(src[src.index('    for pos in range(width)'):][:900])
work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
n = 3
claimed = [False] * n
first = -1
second = -1
pos = 0
for r in range(n):
    if claimed[r]:
        continue
    if work[r][pos]:
        if first < 0:
            first = r
        else:
            if second < 0:
                second = r
print('manual first/second', first, second)