import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.instance import gen_rsa
from lattice_search import family_bd as FB
from lattice_search.model import build_matrix
from flint import fmpz_mat
t0 = time.time()
for delta in (0.20, 0.26, 0.267):
  inst, sec = gen_rsa(bits=512, delta=delta, seed=0)
  for m, t in ((3,1),(4,2)):
    rows, monos = build_matrix(inst, FB.gen_bd(inst.N, inst.e, m, t))
    A = fmpz_mat(rows); n = A.ncols(); full = A.rank()
    rem = [monos[c] for c in range(n) if fmpz_mat([[r[j] for j in range(n) if j != c] for r in rows]).rank() == full]
    print(f'delta={delta} m={m} t={t}: {len(rows)}x{n} rank={full} removable={rem}', flush=True)
print('elapsed', round(time.time()-t0,1))
