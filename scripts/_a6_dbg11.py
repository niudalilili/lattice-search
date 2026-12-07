import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import toy_instance
from lattice_search.model import Shift, build_matrix
from lattice_search import det_analysis as D
from lattice_search import lattice as L
inst = toy_instance()
bad = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2}, 1)]
rows, monos = build_matrix(inst, bad)
print('rows', rows, 'monos', monos)
print('numeric', L.log2_abs_det(rows))
print('helper', D._analytic_and_flag(inst, bad, 'xy'))
print('compare', D.compare_det(inst, bad, order='xy'))
print('report', D.g1_report(inst, bad, order='xy'))
print('gate', D.gate_g1(inst, bad))
print('log2_abs_det type', type(L.log2_abs_det), L.log2_abs_det.__module__)
print('inst.log2_e', inst.log2_e, 'log2(65537)=', math.log2(65537))