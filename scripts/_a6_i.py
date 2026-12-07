from lattice_search import det_analysis as D
work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False, False, False]
print(D._live_candidates(work, claimed, 0, 3))
claimed[0] = True
print(D._live_candidates(work, claimed, 0, 3))
claimed[1] = True
print(D._live_candidates(work, claimed, 0, 3))