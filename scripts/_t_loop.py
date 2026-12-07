D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = 4
claimed = [False] * n
ticks = 0
for c in range(n):
    piv = -1
    for r in range(n):
        if not claimed[r] and D[r][c]:
            piv = r
            break
    print('col', c, 'piv', piv)
    if piv >= 0:
        claimed[piv] = True
        ticks += 1
print('ticks', ticks)