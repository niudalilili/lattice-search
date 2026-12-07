import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB
from lattice_search.lattice import log2_abs_det
from lattice_search import bd_det as BD
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
from math import isqrt
def mk(d):
    return Instance(N=N512,e=E512,delta=d,X=1<<int(round(d*log2(N512))),Y=4*isqrt(N512)+1)
m,t=2,1
v10 = log2_abs_det(build_matrix(mk(0.10), FB.gen_bd_briefed(N512,E512,m,t))[0])
v20 = log2_abs_det(build_matrix(mk(0.20), FB.gen_bd_briefed(N512,E512,m,t))[0])
a10 = BD.log2_det(log2(N512), log2(E512), 0.10, m, t)
a20 = BD.log2_det(log2(N512), log2(E512), 0.20, m, t)
print('exact', v10, v20, 'analytic', a10, a20)
dim = FB.bd_dim(m,t)
target = m*log2(E512) - 0.5*log2(dim) - (dim-1)/4
print('target', target, 'dmax', 0.10 + (target-v10)/((v20-v10)/0.10))
