import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import sqrt
def Vx(m,delta):
    return sum(((m-k+1)*(m-k+2)//2)*(k+delta*m) for k in range(m+1))
for m in (4,16,64,256):
    print(m, round(Vx(m,0.25)/m/m,4), round(Vx(m,0.25)/m**(1.5),4))
