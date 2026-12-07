import math
from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D

inst = Instance(N=10007*10009, e=65537, delta=0.25, X=41, Y=20020)
print('X', inst.X, 'Y', inst.Y, 'e', inst.e)
combo = [Shift({(1, 0): 3, (0, 1): 1}), Shift({(0, 0): 1, (1, 1): 2})]
for ordr in D.order_candidates():
    print('order', ordr, '->', D.triangular_structure(combo, ordr))
print()
nested = [Shift({(1, 0): 1}), Shift({(0, 0): 1, (1, 0): 1})]
for ordr in D.order_candidates():
    print('nested', ordr, D.triangular_structure(nested, ordr))
print('nested compare default', D.compare_det(inst, nested))
print('nested compare xy', D.compare_det(inst, nested, order='xy'))
print()
crossed = [Shift({(0, 0): 1, (2, 0): 1}), Shift({(1, 0): 1, (3, 0): 1})]
for ordr in D.order_candidates():
    print('crossed', ordr, D.triangular_structure(crossed, ordr))
print('crossed compare', D.compare_det(inst, crossed))
