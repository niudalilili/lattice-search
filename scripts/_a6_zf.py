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
norm = D._normalize_order('xy')
print('normalized', norm)
print('with xy  :', D.triangular_structure(rev, 'xy'))
print('with yx  :', D.triangular_structure(rev, 'yx'))
print('with tuple:', D.triangular_structure(rev, ('x', 'y')))
print('order_candidates[0]', D.order_candidates()[0])
print('with cand:', D.triangular_structure(rev, D.order_candidates()[0]))