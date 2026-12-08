import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.instance import gen_rsa
from lattice_search import family_bd as FB
from lattice_search.model import build_matrix
from flint import fmpz_mat
t0 = time.time()
for m, t in ((3,1),(4,1),(5,1)):
    inst, sec = gen_rsa(bits=512, delta=0.26, seed=0)
    rows, monos = build_matrix(inst, FB.gen_bd(inst.N, inst.e, m, t))
    A = fmpz_mat(rows)
    nrows, ncols = A.nrows(), A.ncols()
    # rank of full matrix vs rank after dropping each column
    full = A.rank()
    removable = []
    for c in range(ncols):
        sub = fmpz_mat([[row[j] for j in range(ncols) if j != c] for row in rows])
        if sub.rank() == full:
            removable.append((c, monos[c]))
    print(f'm={m} t={t} dim={nrows}x{ncols} rank={full} removable_columns={removable}', flush=True)
print('elapsed', round(time.time()-t0,1))
