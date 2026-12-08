import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search.instance import gen_rsa
from lattice_search import family_bd as FB, backends
from lattice_search.model import build_matrix
inst, sec = gen_rsa(bits=512, delta=0.25, seed=0)
for m,t in ((5,1),(6,1),(7,1)):
    sh = FB.gen_bd(inst.N, inst.e, m, t)
    rows, monos = build_matrix(inst, sh)
    print('dim', len(rows), flush=True)
    t0=time.time(); R = backends.reduce_basis(rows); print('  LLL', round(time.time()-t0,2),'s', flush=True)
