dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
valid = []
for r in range(4):
    if dense[r][0]:
        valid.append(r)
print('rows nonzero at col0:', valid)
rows = []
for r in range(4):
    if 1 == dense[r][1]:
        rows.append(r)
print('rows with col1 == 1:', rows)
nz = []
for r in range(4):
    for c in range(4):
        if dense[r][c] != 0:
            nz.append((r, c))
print('nonzeros:', nz)