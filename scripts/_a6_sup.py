from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(r, 0): 3, (r + 2, 0): 1}, 0) for r in range(4)]
rows, monos = D._support_matrix(fam)
print('shape', len(rows), len(monos))
print('spans', [D._row_span(r) for r in rows])
import inspect; print(inspect.getsource(D._support_matrix))