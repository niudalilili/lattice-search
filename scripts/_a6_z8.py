import sys, random
sys.path.insert(0, 'tests')
from test_det_analysis import *
from lattice_search import det_analysis as D
from lattice_search.model import Shift
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
rev = list(reversed(shifts))
print('rev tri', D.triangular_structure(rev, 'xy'))
print('orig tri', D.triangular_structure(shifts, 'xy'))
bad_pert = [Shift({(0, 0): 2, (1, 0): 1}), Shift({(0, 0): 2, (1, 0): 2})]
print('pert tri', D.triangular_structure(bad_pert, 'xy'))