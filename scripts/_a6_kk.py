dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
cell = dn[1][0]
row_ref = dn[1]
print('cell is row_ref[0]:', cell is row_ref[0])
z = cell - cell
z = 0 * z if False else z
row_ref[0] = z
print('after direct row_ref write:', dn[1][0], '(expect 0)')
dn2 = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
i, j = 1, 0
dn2[i][j] = 0
print('after indexed write dn2[1][0]:', dn2[1][0], '(expect 0)')