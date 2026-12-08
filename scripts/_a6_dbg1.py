import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix, Instance
inst = toy_instance()
print('--- 1. reversed block family ---')
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
rev = list(reversed(shifts))
print('rev tri  :', D.triangular_structure(rev))
print('rev by xy:', D.triangular_structure(rev, 'xy'))
print('rev M', build_matrix(inst, rev)[0])
print()
print('--- 2. perturbed coefficient ---')
good = lower_family(4, random.Random(8))
print('good tri:', D.triangular_structure(good, 'xy'))
p = dict(good[2].poly)
lead = max(p)
p[lead] = p[lead] + 7
bad = list(good)
bad[2] = Shift(p, good[2].e_power)
print('bad tri :', D.triangular_structure(bad, 'xy'))
print('bad analytic', D.log2_det_analytic(inst, bad, order='xy'))
print('bad report', D.g1_report(inst, bad, order='xy')['status'])
print('good report', D.g1_report(inst, good, order='xy')['status'])