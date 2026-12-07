from lattice_search import det_analysis as D
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
work = [list(r) for r in dense]
print('row0 from 0 =', D._nonzero_from(work[0], 0))
print('row1 from 0 =', D._nonzero_from(work[1], 0))
hits = D._nonzero_from(work[1], 0)
print('hits[0]', hits[0], '== 0 ?', hits[0] == 0)
chosen = 0
print('chosen < 0 ?', chosen < 0)
print('not (chosen < 0) ?', not (chosen < 0))