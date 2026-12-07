import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt, comb

def sup_gamma(delta):
    # gamma >= g for every column (i,j): (i+gamma)delta + j/2 <= m
    return delta + (1.0-delta)/1.0*0  # placeholder

def det_leading(m, t, delta, kind='bd'):
    tot = 0.0
    for k in range(m+1):
        for i in range(m-k+1):
            tot += (i+k)*delta + k*(1-delta)   # x-shift: leading col (i+k, k)
            
        for j in range(1, t+1):
            tot += k*delta + j*0.5 + k*(1-delta)*0
    return tot

for m in (2,3,4,5):
    for delta in (0.20,0.25,0.28,0.29):
        # brute force gamma
        best = None
        for gi in range(0, 4000):
            g = gi/1000.0
            ok = True
            for k in range(m+1):
                for i in range(m-k+1):
                    if (i+k)*delta + k*(1-delta) >= m:
                        ok=False;break
            if ok:
                best = g; break
        print('m',m,'delta',delta,'gamma_max', best)
