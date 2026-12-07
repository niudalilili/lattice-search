import random, sys, math, inspect
sys.path.insert(0, 'tests')
from test_det_analysis import toy_instance, lower_family
from lattice_search.model import Shift, Instance
from lattice_search import det_analysis as D
src = inspect.getsource(D._analytic_and_flag)
print('--- helper source ---')
print(src)
inst = toy_instance()
bad = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2}, 1)]
print('tri', D.triangular_structure(bad, 'xy'))
print('helper', D._analytic_and_flag(inst, bad, 'xy'))
print('log2det', D.log2_det_analytic(inst, bad))
print('det', D.det_analytic(inst, bad))
print('from lattice', __import__('lattice_search.lattice', fromlist=['x']).log2_abs_det(__import__('lattice_search.model', fromlist=['x']).build_matrix(inst, bad)[0]))