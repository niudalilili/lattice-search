import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt, isqrt

def dmax(eps, delta, m, alpha=1.0, beta=1.0):
    W = m*m/2*(1+eps)
    D = m**3*(1-eps)*(1-eps)/2*(alpha+delta) + 0*delta*m**3
    D += eps*m**3/2*((1-eps)*alpha + beta/2)
    return D/m + (W-1)/4 - W*(alpha*m - 0.5)  # margin in bits

def delta_star(eps, alpha=1.0, beta=1.0):
    W = (1+eps)/2
    D = (1-eps)**2/2*(alpha) + eps/2*((1-eps)*alpha + beta/2)
    # margin = [D/m + Wdelta/4 ... ] careful: X-dependence
    return None

# do it properly: margin = m*alpha*lnN - [beta/wn + (wn-1)/4*lnN] where wn = W*m^2
# with beta/lnN = D0 + delta*D1
# margin/lnN = m*alpha - D0/(W m) - delta*D1/(W m) - W*m/4 + marginal
# => at equilibrium: m*alpha - W*m^2/4*... let's do numerically per (eps,m)
def margin_ln(eps, delta, m, alpha=1.0, beta=1.0):
    wn = m*m/2*(1+eps)
    D1 = (1-eps)**2/2*(1.0)
    D0 = (1-eps)**2/2*alpha + eps/2*((1-eps)*alpha + beta/2)
    return m*alpha - (D0 + delta*D1)/wn - (wn-1)/4 + 0

best=None
for ei in range(1, 400):
    eps = ei/400.0
    for mi in range(1, 400):
        m = mi*1.0
        lo, hi = 0.0, 0.6
        if margin_ln(eps, lo, m) <= 0: continue
        for _ in range(50):
            mid=(lo+hi)/2
            if margin_ln(eps, mid, m) > 0: lo=mid
            else: hi=mid
        if best is None or lo > best[0]: best = (lo, eps, m)
print('best delta', round(best[0],4), 'eps', round(best[1],3), 'm', best[2])
print('target', 1-1/sqrt(2))
