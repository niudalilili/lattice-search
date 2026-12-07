from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._nonzero_after)
print(src)
row = [8, 0, 0]
print('after -1:', D._nonzero_after(row, -1))
print('after -1 again:', D._nonzero_after(row, -1))
row2 = [6, 9, 0]
print('row2:', D._nonzero_after(row2, -1))
print('row2 again:', D._nonzero_after(row2, -1))