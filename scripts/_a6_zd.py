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
print('rev tri', D.triangular_structure(rev))
print('diag tri', D.triangular_structure([Shift({(i, 0): i + 1}) for i in range(3)], 'xy'))
print('lower tri', D.triangular_structure(lower_family(4), 'xy'))