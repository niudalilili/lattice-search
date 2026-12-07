def gate(dense, order_cols):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in order_cols:
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        for r in range(n):
            if r == piv:
                continue
            if claimed[r]:
                continue
            if dense[r][c]:
                return False
        claimed[piv] = True
        ticks += 1
    return ticks == n

print('tri?', gate([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]], range(4)), 'expect True')
print('offdiag?', gate([[1,2,0],[0,1,0],[0,0,1]], range(3)), 'expect False')
print('diag?', gate([[1,0],[0,1]], range(2)), 'expect True')
