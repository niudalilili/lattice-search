from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
bad = [Shift({(1, 0): 1}), Shift({(1, 0): 5, (2, 0): 1})]
print('tri', D.triangular_structure(bad, 'xy'))
print('default', D.triangular_structure(bad))
rows, monos = D._support_matrix(bad)
print('rows', rows, 'monos', monos)
print('spans', [D._row_span(r) for r in rows])
print('matrices', build_matrix(inst, bad))