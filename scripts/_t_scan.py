D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
bad = []
for r in range(len(D)):
    for c in range(len(D)):
        if r != 0 or c != 0:
            if r > 0 and D[r][c] == 0:
                continue
            bad.append((r, c, D[r][c]))
print('nonzero off-diagonal lower-left entries:', bad)
claimed = [False, False, False, False]
for c in range(4):
    piv = -1
    for r in range(4):
        if not claimed[r] and D[r][c]:
            piv = r
            break
    print('col', c, 'piv', piv)