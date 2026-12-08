dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
lead = [0, 1, 2, 3]
has_row = [1, 1, 1, 1]
n = 4
width = 4
misfits = 0
for pos in range(width):
    owner = -1
    for r in range(n):
        if has_row[r] == 0:
            continue
        if lead[r] == pos:
            owner = r
    print('pos', pos, 'owner', owner)
    if owner < 0:
        continue
    for r in range(n):
        if r == owner:
            continue
        if has_row[r] == 0:
            continue
        if lead[r] < pos:
            continue
        if dense[r][pos]:
            print('   misfit row', r, 'val', dense[r][pos])
            misfits = misfits + 1
print('misfits', misfits)