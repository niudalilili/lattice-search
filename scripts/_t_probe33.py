D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = len(D)
w = len(D[0])
D[1][0] = 0
D[2][0] = 0
D[2][1] = 0
D[3][0] = 0
D[3][1] = 0
D[3][2] = 0
print('after zeroing:', D)
print('sum', sum(sum(r) for r in D))
claimed = [False] * n
ticks = 0
for c in range(w):
    piv = -1
    for r in range(n):
        if not claimed[r] and D[r][c]:
            piv = r
            break
    if piv < 0:
        continue
    claimed[piv] = True
    ticks += 1
print('ticks', ticks, 'expected 4')