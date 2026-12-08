import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search.instance import gen_rsa
from lattice_search import family_trim as T
from lattice_search.model import build_matrix
inst, sec = gen_rsa(bits=512, delta=0.25, seed=0)
for m,t in ((4,1),(5,1)):
  sh = T.gen(inst.N, inst.e, m, t, 1.0)
  rows, monos = build_matrix(inst, sh)
  piv = [max(s.poly) for s in sh]
  print(m, t, 'pivots', sorted(piv))
  print('   monos', sorted(monos))
  print('   extra', sorted(set(monos)-set(piv)))
