from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
import math
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
fam = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2, (0, 0): -5}, 1), Shift({(2, 0): 6, (0, 0): -4, (1, 0): 5}, 0), Shift({(3, 0): 5, (0, 0): -2, (1, 0): 3, (2, 0): -3}, 1), Shift({(4, 0): 1, (0, 0): 3, (1, 0): 4, (2, 0): -4, (3, 0): 1}, 0)]
for k in range(5):
    p = dict(fam[k].poly)
    lead = max(p)
    p[lead] = p[lead] + 7
    bad = list(fam)
    bad[k] = Shift(p, fam[k].e_power)
    M = build_matrix(inst, bad)[0]
    a = D.log2_det_analytic(inst, bad, 'xy')
    n = L.log2_abs_det(M)
    e = D.exact_det_bareiss(M)
    dp = math.prod(M[r][r] for r in range(5))
    print(k, 'analytic', round(a, 6), 'numeric', round(n, 6), 'exact_log2', round(math.log2(abs(e)), 6), 'diagprod_log2', round(math.log2(abs(dp)), 6) if dp else None)