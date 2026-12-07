from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
good = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2, (0, 0): -5}, 1), Shift({(2, 0): 6, (0, 0): -4, (1, 0): 5}, 0)]
bad = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2, (0, 0): -5}, 1), Shift({(2, 0): 13, (0, 0): -4, (1, 0): 5}, 0)]
for name, fam in (('good', good), ('bad', bad)):
    M = build_matrix(inst, fam)[0]
    print(name, 'dense', M)
    print('   analytic', D.log2_det_analytic(inst, fam, 'xy'), 'numeric', L.log2_abs_det(M), 'exact', D.exact_det_bareiss(M))