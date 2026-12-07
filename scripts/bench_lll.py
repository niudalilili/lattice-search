
import random, time
from flint import fmpz_mat

random.seed(7)
print("dim  entry_bits   flint_lll_s")
for dim, bits in [(40, 300), (80, 300), (120, 600), (160, 600), (200, 1000)]:
    M = [[random.getrandbits(bits) for _ in range(dim)] for _ in range(dim)]
    t = time.time()
    try:
        A = fmpz_mat(M)
        A.lll()
        dt = time.time() - t
        print(f"{dim:>3} {bits:>11} {dt:>12.2f}", flush=True)
    except Exception as e:
        print(f"{dim} ERR {e}", flush=True)
