import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB, bd_det as BD
from lattice_search.lattice import log2_abs_det
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
def mk(d):
    return Instance(N=N512,e=E512,delta=d,X=1<<int(round(d*log2(N512))),Y=4*isqrt(N512)+1)
m,t=2,1
dim = FB.bd_dim(m,t)
need = (m*log2(E512) - 0.5*log2(dim) - (dim-1)/4.0)*dim
print('dim',dim,'need',need)
for d in (0.15,0.20,0.24,0.25,0.30,0.40):
    ex = log2_abs_det(build_matrix(mk(d), FB.gen_bd_briefed(N512,E512,m,t))[0])
    an = BD.log2_det(log2(N512), log2(E512), d, m, t)
    print(f'  d={d} exact={ex:.1f} analytic={an:.1f} below_need={ex<=need}')
