import sys, itertools
sys.path.insert(0, r'D:\Objet\2026\ai\rsa')
from lattice_search import family_bd, verify, instance as im
from lattice_search.model import build_matrix
inst, sec = im.gen_rsa(bits=512, delta=0.24, seed=1)
for m,t in [(5,1),(4,1),(3,1)]:
    sh=family_bd.gen_bd(inst.N,inst.e,m=m,t=t)
    M,monos=build_matrix(inst,sh)
    polys,_=verify._short_polys(inst,M,monos,count=8)
    res=[]
    for a,b in itertools.combinations(range(len(polys)),2):
        r=verify.resultant_wrt_x(polys[a],polys[b])
        res.append(len(r)-1 if r else None)
    nz=[x for x in res if x is not None]
    print('m=%d t=%d pairs=%d nonzero=%d min_deg=%s' % (m,t,len(res),len(nz),min(nz) if nz else None))
    got=verify.recover_factors(inst,M,monos,count=8)
    print('   recover ->', got is not None)