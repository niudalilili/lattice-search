import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
sh = lower_family(4, random.Random(6))
print('result', D.triangular_structure(sh, 'xy'))
print('direct', D._minimal_pivot_echelon([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]))
