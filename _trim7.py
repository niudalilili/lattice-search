import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search.instance import gen_rsa
from lattice_search import family_trim as T, family_bd as FB, verify
from lattice_search.model import build_matrix, score
t0 = time.time()
def recover_at(inst, shifts, m):
    rows, monos = build_matrix(inst, shifts)
    if len(rows) != len(monos):
        return None
    got = verify.recover_factors(inst, rows, monos, count=6)
    return got is not None
print('baseline = family_bd (s=1); DELTA boundary sweep, 512-bit, seed 0')
for m, t in ((4, 1), (5, 1)):
  for s in (1.0, 0.9, 0.75, 0.6):
    res = []
    for delta in (0.24, 0.25, 0.26, 0.265, 0.267, 0.27):
        inst, sec = gen_rsa(bits=512, delta=delta, seed=0)
        sh = T.gen(inst.N, inst.e, m, t, s)
        ok = recover_at(inst, sh, m)
        res.append('S' if ok is None else ('Y' if ok else '.'))
    print(f'  m={m} s={s:<4}: ' + ''.join(res) + '   (0.24 .25 .26 .265 .267 .27)', flush=True)
print('elapsed', round(time.time()-t0,1))
