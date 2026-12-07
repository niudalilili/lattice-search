from lattice_search import det_analysis as D
dn = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
work = [list(r) for r in dn]
print('nf row0 from 0:', D._nonzero_from(work[0], 0))
print('nf row1 from 0:', D._nonzero_from(work[1], 0))
h0 = D._nonzero_from(work[0], 0)
h1 = D._nonzero_from(work[1], 0)
print('len<1 or hits0!=0 for row0:', len(h0) < 1 or h0[0] != 0)
print('len<1 or hits0!=0 for row1:', len(h1) < 1 or h1[0] != 0)
c = -1
print('not (c < 0):', not (c < 0))