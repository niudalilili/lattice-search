import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import multivar as mv

M = 10**18 + 3
r = 1234567
c = (-r * r) % M
f = {(2,): 1, (0,): c}
print('f:', f, 'root', r, 'check', (r * r + c) % M)
out = mv.solve(f, M, bounds=[10**7], max_exp=[2], n_roots=6)
print('dim', out['dim'], 'margin', round(out['margin'], 2), 'roots', out['roots'][:4])
print('analytic vs numeric', round(out['log2_det_analytic'], 3), round(out['log2_det_numeric'], 3))