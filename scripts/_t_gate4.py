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
            if not claimed[r] and r != piv and dense[r][c]:
                return False
        claimed[piv] = True
        ticks += 1
    return ticks == n

D = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
n = 4
claimed = [False] * n
for c in range(4):
    piv = -1
    for r in range(n):
        if not claimed[r] and D[r][c]:
            piv = r
            break
    print('col', c, 'piv', piv)
    if piv >= 0:
        hits = [r for r in range(n) if not claimed[r] and r != piv and D[r][c]]
        print('   hits', hits)
        claimed[piv] = True
print('claimed', claimed)