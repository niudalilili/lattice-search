from lattice_search import det_analysis as D
work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False, False, False]
live = D._live_candidates(work, claimed, 0, 3)
print('live', live, 'len', len(live))
print('len(live) == 0 ?', len(live) == 0)
print('len(live) > 1 ?', len(live) > 1)
if len(live) == 0:
    print('  -> empty branch')
if len(live) > 1:
    print('  -> multi branch')