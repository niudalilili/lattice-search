from lattice_search import det_analysis as D
dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
print('tri misfits (expect 0):', D._residual_misfits(dense, [0, 1, 2, 3], [1, 1, 1, 1], [0, 1, 2, 3]))
d2 = [[1, 2, 0], [0, 1, 0], [0, 0, 1]]
print('upper misfits (expect 1):', D._residual_misfits(d2, [1, 1, 2], [1, 1, 1], [0, 1, 2]))
d3 = [[0, 0, 0, 9], [0, 0, 8, 6], [0, 5, 1, -3], [3, 1, 5, 1]]
print('rev misfits (expect >0):', D._residual_misfits(d3, [3, 3, 3, 3], [1, 1, 1, 1], [0, 1, 2, 3]))