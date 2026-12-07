from lattice_search.model import Shift, Instance, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(r, 0): r + 2, (r + 2, 0): 1}, 0) for r in range(4)]
M = build_matrix(inst, fam)[0]
print('matrix', M)
print('exact det', D.exact_det_bareiss(M), 'log2', L.log2_int(D.exact_det_bareiss(M)))
print('tri default', D.triangular_structure(fam))
for ordr in D.order_candidates():
    print('  ', ordr, D.triangular_structure(fam, ordr))
print('report', D.g1_report(inst, fam))
print('numeric', L.log2_abs_det(M))
