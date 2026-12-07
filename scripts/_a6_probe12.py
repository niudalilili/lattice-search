import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
M = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
n = len(M)
d = [row[:] for row in M]
print('d', d)
print('d[1][0]', d[1][0], 'truthy?', bool(d[1][0]))
used = [False]*n
prev = 1
for c in range(4):
    piv = -1
    for r in range(n):
        if not used[r] and d[r][c]:
            piv = r
            break
    print('col', c, 'piv', piv)
    if piv < 0:
        continue
    blocked = [r for r in range(piv+1, n) if not used[r] and d[r][c]]
    print('   blocked', blocked)
    used[piv] = True
    p = d[piv][c]
    prow = d[piv]
    for r in range(n):
        if used[r]:
            continue
        f = d[r][c]
        if not f:
            continue
        row = d[r]
        d[r] = [prev * row[k] - f * prow[k] for k in range(4)]
    prev = p
    print('   now', d)
