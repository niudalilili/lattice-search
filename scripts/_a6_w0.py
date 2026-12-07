from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D._walk)
print(src[:700])