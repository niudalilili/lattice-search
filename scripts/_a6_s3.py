import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix
import math
inst = toy_instance()
good = lower_family(4, random.Random(8))
signs = [1, -1, 1, -1]
flipped = []
for sgn, s in zip(signs, good):
    p = {}
    for mono in s.poly:
        p[mono] = sgn * s.poly[mono]
    flipped.append(Shift(p, s.e_power))
M = build_matrix(inst, flipped)[0]
print('M', M)
exact = D.exact_det_bareiss(M)
print('exact', exact)
print('tri', D.triangular_structure(flipped, 'xy'))
print('analytic', D.log2_det_analytic(inst, flipped, order='xy'))
print('log2 exact', math.log2(abs(exact)))
rep = D.g1_report(inst, flipped, order='xy')
print(rep)