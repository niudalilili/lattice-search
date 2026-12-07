import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
import math, unittest
tc = TestNonTriangularIsReported('test_crossed_supports_report_not_triangular')
inst = toy_instance()
analytic, numeric, diff = D.compare_det(inst, crossed_family(4))
checks = [
    ('analytic nan', math.isnan(analytic)),
    ('numeric nan', math.isnan(numeric)),
    ('diff None', diff is None),
    ('gate false', not D.gate_g1(inst, crossed_family(4))),
]
for name, ok in checks:
    print(name, ok)
rep = D.g1_report(inst, crossed_family(4))
print('status eq', rep['status'] == 'NOT-TRIANGULAR')
print('triangular is False', rep['triangular'] is False)