import inspect
import lattice_search.det_analysis as D
src = inspect.getsource(D._residual_misfits)
print(src)
dense = [[4, 0, 0, 0], [1, 6, 0, 0], [-3, 5, 3, 0], [-5, -4, -3, 1]]
has = [1, 1, 1, 1]
lead = [0, 1, 2, 3]
n = 4
width = 4
owner = []
for pos in range(width):
    row = -1
    for r in range(n):
        if has[r] == 1:
            if lead[r] == pos:
                row = r
    owner.append(row)
print('owner', owner)
tails = []
for r in range(n):
    tails.append([])
for r in range(n):
    cols = []
    for c in range(width):
        if dense[r][c]:
            cols.append(c)
    tails[r] = cols
print('tails', tails)