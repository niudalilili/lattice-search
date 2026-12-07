D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = len(D)
w = len(D[0])
piv_of = []
free = []
for r in range(n):
    free.append(r)
print('n', n, 'w', w, 'free', free)
for c in range(w):
    first = -1
    for r in range(n):
        if r in free and D[r][c]:
            first = r
            break
    last = -1
    for r in range(n):
        if r in free and D[r][c]:
            last = r
    print(' col', c, 'first', first, 'last', last)
    if first >= 0:
        free.remove(first)