from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._walk)
start = src.index('    for pos in range(width)')
end = src.index('    if status == ', start)
snippet = src[start:end]
print(repr(snippet[:600]))