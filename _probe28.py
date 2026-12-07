import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import isqrt
from repro import wiener
from lattice_search.instance import gen_rsa
import time
t0=time.time()
for seed in range(5):
    inst, sec = gen_rsa(bits=1024, delta=0.28, seed=seed)
    print(seed, 'e_bits', inst.e.bit_length(), 'd_bits', sec.d.bit_length(), 'X_bits', inst.X.bit_length()-1)
print('gen time', time.time()-t0)
