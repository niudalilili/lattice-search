def gate2(dense, order_cols):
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
        claimed[piv] = True
        ticks += 1
        print('  col', c, 'piv', piv)
    return ticks == n

D = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
claimed = [False] * 4
for c in range(4):
    hits = [r for r in range(4) if not claimed[r] and D[r][c]]
    print('col', c, 'hits', hits)
    if not hits:
        continue
    claimed[hits[0]] = True
print('claimed', claimed)