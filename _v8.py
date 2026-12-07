import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2
from lattice_search import bd_det as BD
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
print('log2 N512', log2(N512), 'log2 E512', log2(E512))
for e in (512.0, log2(E512)):
    print(' e=',e, [round(BD.delta_max(log2(N512), e, m, 1),4) for m in (2,4,6)])
# my test used make_instance(N512,E512) -> log2e = log2(E512) = 512 exactly (2^512-something)
print(' E512 bitlen', E512.bit_length(), 'so log2 E512 =', log2(E512))
