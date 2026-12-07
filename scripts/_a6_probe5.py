import sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D

inst = toy_instance()
CROSSED2 = [Shift({(0, 0): 1, (2, 0): 1}), Shift({(1, 0): 2, (3, 0): 3})]
for name, fam in (('CROSSED', CROSSED), ('CROSSED2', CROSSED2)):
    M = build_matrix(inst, fam)[0]
    det_exact = exact_det_bareiss(M)
    print(name, 'det', det_exact, 'log2', math.log2(abs(det_exact)) if det_exact else None)
    print('  tri xy', D.triangular_structure(fam, 'xy'), 'tri diag', D.triangular_structure(fam, {0:1,1:-1}))
    print('  compare default', D.compare_det(inst, fam))
    print('  compare xy', D.compare_det(inst, fam, order='xy'))
    print('  compare diag', D.compare_det(inst, fam, order={0:1,1:-1}))
    print('  report', D.g1_report(inst, fam))
print()
for n in (4, 5):
    good = lower_family(n, random.Random(2))
    print('n', n, 'rows', [s.poly for s in good])
    print('  tri', D.triangular_structure(good, 'xy'))
    print('  compare', D.compare_det(inst, good, order='xy'))
