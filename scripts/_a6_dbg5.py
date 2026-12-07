import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import lower_family
from lattice_search.model import Instance, build_matrix
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
lo = lower_family(5, random.Random(2))
M = build_matrix(inst, lo)[0]
print('M', M)
print('tri', D.triangular_structure(lo, 'xy'))
print('det_analytic', D.det_analytic(inst, lo, 'xy'))
print('bareiss', D.exact_det_bareiss(M))
import flint
print('flint', int(flint.fmpz_mat(M).det()))
print('diag prod', math.prod(M[r][r] for r in range(5)))
print('log2_abs_det', __import__('lattice_search.lattice', fromlist=['x']).log2_abs_det(M))
# column/row order check
rows, monos = D._support_matrix(lo)
print('monos', monos)
print('order_cols', D._sort_columns(monos, ('x','y')))
print('dense', [[rows[r][c] for c in D._sort_columns(monos, ('x','y'))] for r in range(5)])