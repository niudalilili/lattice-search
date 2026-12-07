def gateL(dense):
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
        below = [r for r in range(piv + 1, n) if not claimed[r] and dense[r][c]]
        print(' col', c, 'piv', piv, 'below', below)
        if below:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
tr = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
print('IS TRI', gateL(tr), 'expect True')
print('OFF', gateL([[1,0,0],[0,1,2],[0,0,1]]), 'expect False')