def gateV(dense, width):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(width):
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        hits = [r for r in range(n) if not claimed[r] and r != piv and dense[r][c]]
        print('   DBG col', c, 'piv', piv, 'hits', hits)
        if hits:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
print('tri?', gateV([[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]], 4), 'expect True')