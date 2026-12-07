print('A')
D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
def gate(dense):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(n):
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                break
        print('   col', c, 'piv', piv)
        if piv < 0:
            continue
        hits = [r for r in range(n) if not claimed[r] and r != piv and dense[r][c]]
        print('   hits', hits)
        if hits:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
print('tri?', gate(D), 'expect True')
print('off?', gate([[1, 2, 0], [0, 1, 0], [0, 0, 1]]), 'expect False')