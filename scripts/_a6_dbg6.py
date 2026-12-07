import math
from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)

print('inst.X', inst.X, 'inst.Y', inst.Y)
print('log2 X', math.log2(inst.X), 'log2 Y', math.log2(inst.Y))

def trace(shifts, label):
    tri = D.triangular_structure(shifts, 'xy')
    tot = 0.0
    for r, mono in tri:
        s = shifts[r]
        c = s.poly.get(mono)
        term = math.log2(abs(c)) + mono[0]*math.log2(inst.X) + mono[1]*math.log2(inst.Y) + s.e_power*math.log2(inst.e)
        tot += term
        print(' ', label, r, mono, 'c', c, 'ep', s.e_power, 'term', round(term, 6), 'running', round(tot, 6))
    return tot

good = [Shift({(r, 0): r + 2}, 0) for r in range(3)]
print('good analytic', trace(good, 'good'))
bad = [Shift({(0, 0): 1}, 0), Shift({(0, 0): 2, (1, 0): 3}, 1), Shift({(0, 0): 2, (1, 0): 9, (2, 0): 4}, 0)]
print('bad  analytic', trace(bad, 'bad'))
print('good det', D.det_analytic(inst, good))
print('bad  det', D.det_analytic(inst, bad))
print('good log2det', D.log2_det_analytic(inst, good))
print('bad  log2det', D.log2_det_analytic(inst, bad))