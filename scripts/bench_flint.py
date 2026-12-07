
import random, time
random.seed(1)

try:
    import flint
    print("python-flint", flint.__version__)
except Exception as e:
    print("IMPORT FAIL", e); raise SystemExit(1)

from flint import fmpz_poly, fmpz_mat, fmpz

for deg in (5, 8, 10, 12):
    bits = 3000
    a = [random.getrandbits(bits) for _ in range(deg + 1)]
    b = [random.getrandbits(bits) for _ in range(deg + 1)]
    f = fmpz_poly(a)
    g = fmpz_poly(b)
    t = time.time()
    r = f.resultant(g)
    dt = time.time() - t
    print(f"deg={deg} bits={bits} flint_resultant={dt:.3f}s bits_out={int(abs(r)).bit_length()}", flush=True)
