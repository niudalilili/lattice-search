import sys
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
M = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
import traceback
try:
    print('direct', D._minimal_pivot_echelon(M))
except Exception:
    traceback.print_exc()
d = D._minimal_pivot_echelon
print('func module', d.__module__, d.__qualname__)
print('globals has len?', 'len' in d.__globals__)
for name in ('range','len','bool','list'):
    print(name, d.__globals__.get(name))
