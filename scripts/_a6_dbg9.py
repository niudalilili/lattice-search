import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import toy_instance, lower_family
from lattice_search.model import Shift, build_matrix
from lattice_search import det_analysis as D
inst = toy_instance()
good = lower_family(5, random.Random(2))
good2 = [Shift({(1, 0): 1})]
print('gate good', D.gate_g1(inst, good, order='xy'))
bad = [Shift({(0, 0): 1}, 0), Shift({(1, 0): 2}, 1)]
print('gate bad-e', D.gate_g1(inst, bad, order='xy'), D.g1_report(inst, bad, order='xy')['diff'], -math.log2(inst.e))
bigger = D.Instance(N=inst.N, e=inst.e, delta=inst.delta, X=inst.X * 3, Y=inst.Y)
print('gate X', D.gate_g1(bigger, good, order='xy'), D.g1_report(bigger, good, order='xy')['status'])
rep = D.g1_report(inst, good, order='xy')
print('keys ok', sorted(rep))
hi = D.Instance(N=2 ** 512 - 1, e=2 ** 1024 - 1, delta=0.3, X=1 << 300, Y=1 << 512)
print('huge', D.g1_report(hi, [Shift({(1, 0): 3}, e_power=10), Shift({(0, 1): 5}, e_power=9)]))