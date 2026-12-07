import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import bd_det as BD
from math import log2
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
print('log2N', log2(N512), 'log2e', log2(E512))
for m in (2,4,6):
    print(m, [round(BD.margin(log2(N512), log2(E512), d, m, 1),2) for d in (0.20,0.25,0.30,0.35)])
