import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt
def delta0(s, tau):
    # 2d + 3tau^2+9tau+3 = 0  -> d = -(3tau^2+9tau+3)/2  (negative) => rate>0 always
    return 0.0
import itertools
best = (0,0,-9)
for si in range(0, 41):
    s = si/20.0
    for ti in range(0, 41):
        tau = ti/20.0*1.5
        if s + 2*tau == 0: continue
        # boundary where rate = 0 needs delta<0 -> no boundary; use delta_max = 0.5 check
        r05 = (1+3*tau*(tau+3)+3)/(6*(s+2*tau))
        r029 = (2*0.29+3*tau*(tau+3)+3)/(6*(s+2*tau))
        good = -r029
        if good > best[2]: best = (s, tau, good, r05, r029)
print('best s,tau for delta=0.29:', best)
for s in (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0):
  for tau in (0.0, 0.1, 0.2, 0.3, 0.5):
    r = (2*0.29+3*tau*(tau+3)+3)/(6*(s+2*tau)) if (s+2*tau)>0 else None
    print(f's={s} tau={tau} rate(0.29)={r:.4f}' if r else '')
