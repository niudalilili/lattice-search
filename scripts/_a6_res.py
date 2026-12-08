from lattice_search import det_analysis as D
import inspect
print(inspect.getsource(D._residual_misfits))
dense = [[1, 0, 0, 0], [2, 3, 0, 0], [0, 0, 4, 0], [0, 0, 0, 5]]
lead = [0, 1, 2, 3]
has = [1, 1, 1, 1]
print('misfits tri:', D._residual_misfits(dense, lead, has, [0, 1, 2, 3]))
dense2 = [[1, 2, 0], [0, 1, 0], [0, 0, 1]]
print('misfits upper:', D._residual_misfits(dense2, [1, 1, 2], [1, 1, 1], [0, 1, 2]))