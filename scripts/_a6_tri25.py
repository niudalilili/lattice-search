from lattice_search import det_analysis as D
import inspect
print(inspect.getsource(D._walk)[:1200])
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead = [0, 1, 2, 3, 4]
print('walk ->', D._walk(dense, lead, 5, 5))