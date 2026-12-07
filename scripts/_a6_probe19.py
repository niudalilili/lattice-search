n = 4
dense = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
claimed = [False] * n
piv = 0
for r in range(n):
    print(r, 'claimed', claimed[r], 'r!=piv', r != piv, 'dense', dense[r][0], 'truthy', bool(dense[r][0]))
    if not claimed[r] and r != piv and dense[r][0]:
        print('  BLOCK at', r)
        break