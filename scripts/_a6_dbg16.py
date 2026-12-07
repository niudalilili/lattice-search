from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2, (0, 0): -5}, 1), Shift({(2, 0): 6, (0, 0): -4, (1, 0): 5}, 0), Shift({(3, 0): 5, (0, 0): -2, (1, 0): 3, (2, 0): -3}, 1)]
p = dict(fam[2].poly)
p[(2, 0)] = 13
bad = list(fam)
bad[2] = Shift(p, 0)
M = build_matrix(inst, bad)[0]
print('dense', M)
print('analytic', D.log2_det_analytic(inst, bad, 'xy'))
print('numeric ', L.log2_abs_det(M))
print('exact   ', D.exact_det_bareiss(M))
import math
print('diagprod', math.prod(M[r][r] for r in range(4)))