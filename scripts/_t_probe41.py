def gateB(dense):
    n = len(dense)
    ticks = 0
    for c in range(n):
        piv = -1
        for r in range(n):
            if dense[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        if piv != c:
            print('   mismatch at col', c, 'piv', piv)
            return False
        ticks += 1
    return ticks == n
print('--tri', gateB([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]), 'expect True')
print('--off', gateB([[1,2,0],[0,1,0],[0,0,1]]), 'expect False')
print('--upper', gateB([[1,2,3],[0,1,4],[0,0,1]]), 'expect False')
print('--diag', gateB([[1,0],[0,1]]), 'expect True')