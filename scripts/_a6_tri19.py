from lattice_search import det_analysis as D
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead = [0, 1, 2, 3, 4]
claimed = [False] * 5
status = 'ok'
free = 5
for pos in range(5):
    live = D._live_rows(dense, claimed, pos)
    print('pos', pos, 'live', live)
    if len(live) > 1:
        print('   -> multi'); status = 'multi'; break
    claimed[live[0]] = True
print('status', status, 'claimed', claimed)