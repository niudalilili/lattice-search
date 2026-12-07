import sys, math, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
inst = toy_instance()
print('toy X', inst.X, 'Y', inst.Y, 'e', inst.e)
good = lower_family(4, random.Random(6))
for s in good:
    print('  ', s.poly, 'totdeg', max(i+j for i,j in s.poly), 'ep', s.e_power)
print('tri', D.triangular_structure(good, 'xy'))
print('cmp', D.compare_det(inst, good, order='xy'))
print('numeric', numeric_log2_det(build_matrix(inst, good)[0]))
print('exact', exact_log2_det(build_matrix(inst, good)[0]))
print('analytic', D.log2_det_analytic(inst, good, order='xy'))

good5 = lower_family(5, random.Random(2))
print('n5 tri', D.triangular_structure(good5, 'xy'))
print('n5 rows', [sorted(s.poly) for s in good5])
print('CROSSED tri xy', D.triangular_structure(CROSSED, 'xy'), 'diag', D.triangular_structure(CROSSED, {0: 1, 1: -1}))
print('CROSSED cmp', D.compare_det(inst, CROSSED))
M = build_matrix(inst, CROSSED)[0]
print('CROSSED exact det', exact_det_bareiss(M), 'log2', math.log2(abs(exact_det_bareiss(M))))
