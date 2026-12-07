D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = 4
for c in range(n):
    piv = -1
    for r in range(n):
        if D[r][c]:
            piv = r
            break
    print('col', c, 'piv_first', piv)
for c in range(n):
    piv = -1
    for r in range(n):
        if D[r][c]:
            piv = r
            break
    print('col', c, 'piv_second', piv)
piv = -1
for r in range(n):
    if D[r][0]:
        piv = r
        break
print('col 0 piv_third', piv)