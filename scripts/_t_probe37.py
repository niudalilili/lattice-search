D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
S = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
S[1][0] = 0
print('S after zeroing', S)
print('D untouched?', D)
cols = [[D[r][c] for r in range(4)] for c in range(4)]
print('cols', cols)
print('col0 bools', [(not False) and cols[0][r] for r in range(4)])