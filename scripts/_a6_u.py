from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._walk_columns)
start = src.index('    for pos in range(width)')
print(src[start:start+800])