from lattice_search import det_analysis as D
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
claimed = [False] * 5
print('live0', D._live_rows(dense, claimed, 0))
claimed[0] = True
print('live0 after claim', D._live_rows(dense, claimed, 0))
claimed[1] = True
print('live0 after 2', D._live_rows(dense, claimed, 0))
print('live1', D._live_rows(dense, claimed, 1))