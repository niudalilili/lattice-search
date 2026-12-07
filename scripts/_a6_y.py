from lattice_search import det_analysis as D
import inspect
print(inspect.getsource(D._walk_columns)[:1500])
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead, _ = D._lead_columns(dense)
print(D._walk_columns(dense, lead, 3, 3))