import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
import math
inst = toy_instance()
fam = crossed_family(4)
rep = D.g1_report(inst, fam)
print(rep)
a = rep['analytic']
print('isfinite', math.isfinite(a), 'isnan', math.isnan(a))
print('numeric finite', math.isfinite(rep['numeric']))
print('diff is None', rep['diff'] is None)
print('status', rep['status'], 'ok', rep['ok'])