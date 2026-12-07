import random, sys, math
sys.path.insert(0, 'tests')
from test_det_analysis import lower_family
from lattice_search.model import Instance, Shift
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
lo = lower_family(5, random.Random(2))
p = dict(lo[2].poly)
i, j = next(iter(p))
p[(i, j)] += 7
bad = list(lo)
bad[2] = Shift(p, lo[2].e_power)
for name, fam in (('lo', lo), ('bad', bad)):
    tri = D.triangular_structure(fam, 'xy')
    print(name, 'tri', tri)
    tot = 0.0
    for r, mono in tri:
        s = fam[r]
        c = s.poly.get(mono)
        term = math.log2(abs(c)) + mono[0] * math.log2(inst.X) + mono[1] * math.log2(inst.Y) + s.e_power * math.log2(inst.e)
        print('   r', r, 'mono', mono, 'c', c, 'ep', s.e_power, 'term %.6f' % term)
        tot += term
    print('   total %.9f' % tot)
    print('   log2_det_analytic %.9f' % D.log2_det_analytic(inst, fam, 'xy'))
    print('   _analytic_and_flag', D._analytic_and_flag(inst, fam, 'xy'))