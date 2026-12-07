import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix
inst = toy_instance()
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
rev = list(reversed(shifts))
print('rev tri', D.triangular_structure(rev, 'xy'))
print('rev M', build_matrix(inst, rev)[0])
good = lower_family(4, random.Random(8))
print('lower tri', D.triangular_structure(good, 'xy'))
print('lower report', D.g1_report(inst, good, order='xy')['status'])
bad = list(good)
p = dict(good[2].poly)
lead = max(p)
p[lead] = p[lead] + 7
bad[2] = Shift(p, good[2].e_power)
print('bad report', D.g1_report(inst, bad, order='xy'))