from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
import inspect
src = inspect.getsource(D.triangular_structure)
print(src[src.index('    rows, monos'):])