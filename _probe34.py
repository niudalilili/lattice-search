import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det
from flint import fmpz_mat

N = (1 << 255) + 12345 * (1 << 127) + 7
e = (1 << 256) - 159
m,t=3,1
for d in (0.20,0.25,0.29):
    X = 1 << int(round(d*log2(N))); Y = 2*isqrt(N)+1
    io = Instance(N=N,e=e,delta=d,X=X,Y=Y)
    sh=FB.gen_bd(N,e,m,t)
    rows,monos=build_matrix(io,sh)
    print('dim',len(rows),'cols',len(monos))
    try:
        print('  log2_abs_det', log2_abs_det(rows))
    except Exception as ex:
        print('  log2_abs_det raised', type(ex).__name__, ex)
    dd=fmpz_mat(rows).det(); print('  exact', log2(abs(int(dd))))
    # emulate: per-row scaling
    sc=[max(abs(int(x)) for x in r) for r in rows]
    print('  row scale bits', [s.bit_length() for s in sc])
