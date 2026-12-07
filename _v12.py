import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2
from lattice_search import bd_det as BD
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
for m in (2,4,6,10):
    lo,hi=0.10,0.45
    for _ in range(45):
        mid=(lo+hi)/2
        best=max(BD.margin(log2(N512),log2(E512),mid,m,t) for t in range(0,m+2))
        if best>0: lo=mid
        else: hi=mid
    print('m',m,'bs delta_max',round(lo,4),'BD.delta_max',round(BD.delta_max(log2(N512),log2(E512),m),4))
