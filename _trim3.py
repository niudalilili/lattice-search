import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.instance import gen_rsa
from lattice_search import family_bd as FB
from lattice_search.model import build_matrix, score
inst, sec = gen_rsa(bits=512, delta=0.25, seed=0)
sh = FB.gen_bd(inst.N, inst.e, 4, 1)
rows, monos = build_matrix(inst, sh)
print('dim', len(rows), 'square', len(rows)==len(monos))
from lattice_search import backends
t0=time.time(); R = backends.reduce_basis(rows); print('LLL dim20', round(time.time()-t0,3), 's')
from lattice_search import verify
t0=time.time(); got = verify.recover_factors(inst, rows, monos, count=6); print('recover', got is not None, round(time.time()-t0,3),'s')
