def gate9(dense):
    n = len(dense)
    claimed = [False] * n
    for c in range(n):
        cand = [r for r in range(n) if not claimed[r] and dense[r][c]]
        print('col', c, 'cand', cand, 'claimed_in_func', claimed)
        if not cand:
            continue
        claimed[cand[0]] = True
D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
gate9(D)
claimed = [False, False, False, False]
claimed[0] = True
print('module-level free', [r for r in range(4) if not claimed[r]])
claimed[1] = True
print('module-level free', [r for r in range(4) if not claimed[r]])