import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.instance import gen_rsa
from lattice_search import family_bd as FB, verify
from lattice_search.model import build_matrix, score
t0=time.time()
for m in (6, 7):
  for delta in (0.20, 0.24, 0.26, 0.267):
    inst, sec = gen_rsa(bits=512, delta=delta, seed=0)
    sh = FB.gen_bd(inst.N, inst.e, m, 1)
    rows, monos = build_matrix(inst, sh)
    if len(rows) != len(monos):
        print(f'm={m} delta={delta} NOT SQUARE {len(rows)}/{len(monos)}'); continue
    sc = score(inst, sh, m=m)
    got = verify.recover_factors(inst, rows, monos, count=6)
    print(f'  m={m} d={delta} dim={len(rows)} margin={sc.margin:+8.1f} recovered={got is not None}', flush=True)
print('elapsed', round(time.time()-t0,1))
