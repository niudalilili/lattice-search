
import random, sys, time
from sympy import symbols, resultant, Poly, ZZ
x, y = symbols('x y')
random.seed(1)

def randpoly(dx, dy, bits):
    p = 0
    for i in range(dx + 1):
        for j in range(dy + 1):
            p += random.getrandbits(bits) * x**i * y**j
    return p

for deg, bits in [(3, 2000), (4, 2000), (5, 2000)]:
    f = randpoly(deg, deg, bits)
    g = randpoly(deg, deg, bits)
    t = time.time()
    r = resultant(f, g, x)
    dt = time.time() - t
    p = Poly(r, y, domain=ZZ)
    mb = max(abs(int(c)).bit_length() for c in p.all_coeffs())
    print(f"deg={deg} coeff_bits={bits} resultant={dt:.2f}s out_deg={p.degree()} out_max_bits={mb}", flush=True)
