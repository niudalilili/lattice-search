import random, math
from lattice_search.model import Shift, Instance, build_matrix
from lattice_search import det_analysis as D
from lattice_search.instance import gen_rsa

inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)

def square_crossed(inst, n=4):
    shifts = []
    for r in range(n):
        p = {(r, 0): r + 2, (r + 2, 0): 1}
        shifts.append(Shift(p, 0))
    return shifts

fam = square_crossed(inst)
rows, monos = D._support_matrix(fam)
print('rows', rows)
print('monos', monos)
spans = [D._row_span(r) for r in rows]
print('spans', spans)
rho = 2 * 1 + 0
allidx = range(len(monos))
key = D._sort_key(('x','y'))
print('allidx before', type(allidx), allidx)
kept = [c for c in None or allidx if max(sp[1] for sp in spans) >= c] if False else None
_ = [c for c in allidx]
print('allidx after', type(allidx), allidx)
ids = [i for i in None or allidx] if False else None
_ = [i for i in allidx]
print('allidx after2', type(allidx), allidx)
z = [i for i in allidx if i in ids] if False else None
_ = [i for i in allidx]
print('allidx after3', type(allidx), allidx)
_ = [i for i in range(len(monos))]
print('allidx after4', type(allidx), allidx)
allidx = [c for c in allidx]
print('allidx after5 (assigned)', type(allidx), allidx)
allidx2 = [c for c in allidx]
print('allidx after6', type(allidx2), allidx2)
_ = [i for i in allidx2]
print('allidx after7', type(allidx2), allidx2)

N, sec = gen_rsa(bits=128, delta=0.28, seed=7)
print('secret attrs', [a for a in dir(sec) if not a.startswith('_')], 'y0', getattr(sec, 'y0', 'NONE'))
print('inst attrs', [a for a in dir(N) if not a.startswith('_')])
