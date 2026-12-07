import lattice_search.det_analysis as D
dense = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = len(dense)
claimed = [False] * n
ticks = 0
for c in range(4):
    piv = -1
    for r in range(n):
        if not claimed[r] and dense[r][c]:
            piv = r; break
    print('col', c, 'piv', piv)
    if piv < 0: continue
    for r in range(n):
        if not claimed[r] and r != piv and dense[r][c]:
            print('  BLOCK', r, dense[r][c]); break
    else:
        claimed[piv] = True; ticks += 1
        continue
    break
print('ticks', ticks, 'dense[r][c] type', type(dense[1][0]), repr(dense[1][0]))