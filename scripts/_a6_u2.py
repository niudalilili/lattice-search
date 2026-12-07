import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift, build_matrix, Instance
inst = toy_instance()
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
print('rows', [s.poly for s in shifts])
print('tri direct', D.triangular_structure(shifts, 'xy'))
rev = list(reversed(shifts))
print('rev tri', D.triangular_structure(rev, 'xy'))
print('rev tri default', D.triangular_structure(rev))
M = build_matrix(inst, rev)[0]
print('rev M', M)
print('report', D.g1_report(inst, rev, order='xy'))