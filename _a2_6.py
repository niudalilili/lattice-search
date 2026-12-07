import sys, time
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix, score
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det
from lattice_search.bound import rsa_key_poly
from lattice_search import poly as P
from flint import fmpz_mat

# --- build a REAL 512-bit RSA instance with d ~ N^0.28 and y0 = p+q ---
import random
from lattice_search.instance import gen_rsa
for seed in range(6):
    inst, sec = gen_rsa(bits=512, delta=0.28, seed=seed)
    print('seed', seed, 'y0 bits', sec.y0.bit_length(), 'Y bits', inst.Y.bit_length(), 'y0<Y', sec.y0 < inst.Y, 'k<X', sec.k < inst.X, 'd bits', sec.d.bit_length())
    if seed == 0:
        N, e = inst.N, inst.e
        p, q, k, y0 = sec.p, sec.q, sec.k, sec.y0
print()
f = rsa_key_poly(N)
def ev(pol,x,y): return sum(c*x**i*y**j for (i,j),c in pol.items())
print('f(k,y0) % e =', ev(f,k,y0) % e, '  k*(N+1-y0)+1 == e*d ?', k*(N+1-y0)+1 == e*sec.d)

print()
print('=== all four variants: do ALL 49-ish rows vanish mod e^m at the TRUE root? (m=3,t=2) ===')
for name, gen in FB.VARIANTS.items():
    sh = gen(N, e, 3, 2)
    bad = sum(1 for s in sh if (ev(s.poly,k,y0)*pow(e,s.e_power)) % e**3)
    print(f'  {name:8s} rows={len(sh):3d} rows_not_divisible_by_e^3_at_root={bad}')
