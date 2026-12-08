import os, sys, random
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import det_analysis as det
from lattice_search.model import Instance, Shift

inst = Instance(N=10007*10009, e=65537, delta=0.25, X=41, Y=20020)
rng = random.Random(21)
shifts = []
for r in range(4):
    p = {(r, r): rng.randint(1, 9)}
    for c in range(r + 1, 4):
        p[(c, c)] = rng.randint(-6, 6) or 1
    shifts.append(Shift(p, 0))
flipped = list(reversed(shifts))
print('direct  :', det.triangular_structure(shifts, 'xy'))
print('flipped :', det.triangular_structure(flipped, 'xy'))
rep = det.g1_report(inst, flipped, order='xy')
print('report  :', {k: rep[k] for k in ('status','analytic','numeric','diff','rel')})