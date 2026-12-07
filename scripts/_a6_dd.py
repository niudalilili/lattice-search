from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._walk_columns)
start = src.index('        chosen = -1')
print(src[start:start + 600])