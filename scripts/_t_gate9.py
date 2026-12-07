def gate7(dense):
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
        for r in range(n):
            if r == piv:
                continue
            if claimed[r]:
                continue
            if dense[r][c]:
                print('   BLOCK', c, r)
                return False
        claimed[piv] = True
        ticks += 1
        print('   claimed', c, 'by', piv)
    return ticks == n
print('tri?', gate7([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]), 'expect True')