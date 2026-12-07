def gateH(dense):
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
        print('   col', c, 'piv', piv, 'hits', hits)
        if not hits:
            claimed[piv] = True
            ticks += 1
            continue
        return False
    return ticks == n
print('tri?', gateH([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]), 'expect True')
print('off?', gateH([[1,2,0],[0,1,0],[0,0,1]]), 'expect False')
print('diag?', gateH([[1,0],[0,1]]), 'expect True')