dense = [[4, 0, 0, 0], [1, 6, 0, 0], [-3, 5, 3, 0], [-5, -4, -3, 1]]
n = 4
width = 4
row1 = []
for c in range(width):
    row1.append(dense[1][c])
print('collected row1:', row1)
nz = []
for c in range(width):
    if dense[1][c]:
        nz.append(c)
print('nonzero cols of row1:', nz)
print('direct:', dense[1][0], dense[1][1], dense[1][2], dense[1][3])