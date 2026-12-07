import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
N=(1<<1023)+1199*(1<<512)+0x123456789ABCDEF
print('N bits', N.bit_length(), 'log2N', log2(N))
print('Y bits', (2*isqrt(N)+1).bit_length())
for d in (0.25,0.29,0.33): print(d, (1 << int(round(d*log2(N)))).bit_length()-1)
