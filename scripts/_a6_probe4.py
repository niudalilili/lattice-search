import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
import random
from lattice_search import det_analysis as D

for seed in (0, 11):
    sh = row_ladder(6, random.Random(seed))
    print('seed', seed)
    for s in sh:
        print('  ', s.poly, s.e_power)
    print('  tri xy:', D.triangular_structure(sh, 'xy'))
    print('  tri default:', D.triangular_structure(sh))
