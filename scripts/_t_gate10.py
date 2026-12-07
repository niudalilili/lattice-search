def gate10(dense):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(n):
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        for r in range(piv + 1, n):
            if not claimed[r] and dense[r][c]:
                return False
        claimed[piv] = True
        ticks += 1
    return ticks == n

D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
print('tri?', gate10(D), 'expect True')
print('offdiag?', gate10([[1,2,0],[0,1,0],[0,0,1]]), 'expect False')
print('diag?', gate10([[1,0],[0,1]]), 'expect True')
print('crossed?', gate10([[1,0,1],[0,1,0]]), 'expect False')

claimed = [False, False]
print('bool sanity', [not claimed[r] and r != 0 and D[r][0] for r in range(len(D)) if True or True])