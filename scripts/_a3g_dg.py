import sys
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=512, delta=0.24, seed=1)
sh=family_bd.gen_bd(inst.N,inst.e,m=5,t=1)
M,monos=build_matrix(inst,sh)
polys,_=verify._short_polys(inst,M,monos,count=8)
print('deg_x/deg_y per poly:')
for i,h in enumerate(polys):
    print('  h%d degx=%d degy=%d' % (i, verify._degree_x(h), max(j for _,j in h)))