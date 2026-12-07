D = [[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]]
n = len(D)
w = len(D[0])
col = [list(r) for r in D]
claimed = [False] * n
facts = []
for c in range(w):
    piv = -1
    for r in range(n):
        if not claimed[r] and col[r][c]:
            piv = r
            break
    if piv < 0:
        continue
    hits = [r for r in range(n) if not claimed[r] and r != piv and col[r][c]]
    facts.append((c, piv, hits))
    if hits:
        break
    claimed[piv] = True
print('facts', facts)

# same but 'col' renamed 'grid' and guard using 'if claimed[r] is False'
grid = [list(r) for r in D]
claimed = [False] * n
facts = []
for c in range(w):
    piv = -1
    for r in range(n):
        if claimed[r] is False and grid[r][c]:
            piv = r
            break
    if piv < 0:
        continue
    hits = [r for r in range(n) if claimed[r] is False and r != piv and grid[r][c]]
    facts.append((c, piv, hits))
    if hits:
        break
    claimed[piv] = True
print('facts2', facts)