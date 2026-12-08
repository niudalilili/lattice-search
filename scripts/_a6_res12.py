from lattice_search import det_analysis as D
print('tri  :', D._residual_misfits([[4,0,0,0],[1,6,0,0],[-3,5,3,0],[-5,-4,-3,1]], [0,1,2,3], [1,1,1,1], [0,1,2,3]))
print('upper:', D._residual_misfits([[1,2,0],[0,1,0],[0,0,1]], [1,1,2], [1,1,1], [0,1,2]))
print('rev  :', D._residual_misfits([[0,0,0,9],[0,0,8,6],[0,5,1,-3],[3,1,5,1]], [3,3,3,3], [1,1,1,1], [0,1,2,3]))