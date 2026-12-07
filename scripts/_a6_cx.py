from lattice_search.model import Instance, Shift, build_matrix
from lattice_search import det_analysis as D
inst = Instance(N=10007 * 10009, e=65537, delta=0.25, X=41, Y=20020)
def crossed(n):
    out = []
    for r in range(n):
        p = {}
        for c in range(n):
            p[(c, 0)] = r + c + 1
        out.append(Shift(p, 0))
    return out
fam = crossed(4)
rows, monos = D._support_matrix(fam)
print('rows', rows)
print('tri', D.triangular_structure(fam, 'xy'))
print('tri default', D.triangular_structure(fam))
print('report', D.g1_report(inst, fam))
M = build_matrix(inst, fam)[0]
print('shape', len(M), len(M[0]))
print('det', D.exact_det_bareiss(M) if len(M) == len(M[0]) else 'not square')
print('diag', [M[r][r] for r in range(4)])