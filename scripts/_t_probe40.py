def gateA(dense):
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
        hits = [r for r in range(n) if not claimed[r] and r != piv and dense[r][c]]
        if len(hits) > 0:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
tr = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
print('IS TRI', gateA(tr), 'expect True')
print('OFF', gateA([[1,2,0],[0,1,0],[0,0,1]]), 'expect False')