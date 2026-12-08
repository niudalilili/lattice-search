dense = [[4, 0, 0, 0], [1, 6, 0, 0], [-3, 5, 3, 0], [-5, -4, -3, 1]]
lead = [0, 1, 2, 3]
has_row = [1, 1, 1, 1]
pos = 0
n = 4
mine = []
for r in range(n):
    if has_row[r] == 1 and lead[r] == pos:
        mine.append(r)
print('mine', mine)
owner = mine[0]
print('owner', owner)
cnt = 0
for r in range(n):
    if r == owner:
        print('  skip owner', r)
        continue
    if has_row[r] == 0:
        continue
    if lead[r] < pos:
        continue
    for c in range(4):
        if dense[r][c]:
            if c == pos:
                print('   MISFIT r', r, 'c', c)
                cnt = cnt + 1
print('cnt', cnt)