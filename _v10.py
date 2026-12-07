import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from math import log2, isqrt
from lattice_search.model import Instance, build_matrix
from lattice_search import family_bd as FB, bd_det as BD
from lattice_search.lattice import log2_abs_det
from lattice_search.bound import SuccessCondition
N512=(1<<511)+12345*(1<<255)+7; E512=(1<<512)-159
def mk(d):
    return Instance(N=N512,e=E512,delta=d,X=1<<int(round(d*log2(N512))),Y=4*isqrt(N512)+1)
m,t=2,1
sh = FB.gen_bd_briefed(N512,E512,m,t)
rows,monos = build_matrix(mk(0.245), sh)
print('rows',len(rows),'monos',len(monos))
ld = log2_abs_det(rows)
c = SuccessCondition(len(rows), ld, log2(E512), m)
print('cond margin', c.margin)
print('my need-based margin', m*log2(E512)-0.5*log2(len(rows)) - (ld/len(rows)+(len(rows)-1)/4))
print('bd_det margin at 0.245:', BD.margin(log2(N512), log2(E512), 0.245, m, t))
