import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search.instance import gen_rsa
from lattice_search import family_trim as T, family_bd as FB
from lattice_search.model import build_matrix, score
inst, sec = gen_rsa(bits=512, delta=0.25, seed=0)
for m, t in ((4,1),(5,1),(2,1)):
  for s in (1.0, 0.8, 0.7, 0.6, 0.5, 0.4):
    sh = T.gen(inst.N, inst.e, m, t, s)
    rows, monos = build_matrix(inst, sh)
    sq = len(rows)==len(monos)
    marg = None
    if sq:
        try: marg = round(score(inst, sh, m=m).margin,1)
        except Exception as e: marg = type(e).__name__
    print(f'm={m} t={t} s={s}: rows={len(rows):2d} cols={len(monos):2d} square={sq} margin={marg}')
