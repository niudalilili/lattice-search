from lattice_search import det_analysis as D
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead = [0, 1, 2, 3, 4]
print('reduced', D._reduced_rows(dense, [False]*5)[:2])
st, cl = D._walk(dense, lead)
print('status', st, 'claimed', cl)