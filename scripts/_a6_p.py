from lattice_search import det_analysis as D
dense = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
lead = [0, 1, 2]
work = [list(r) for r in dense]
claimed = [False] * 3
rank = [-1] * 3
n = 3
for pos in range(3):
    chosen = -1
    for r in range(n):
        if lead[r] < 0 or claimed[lead[r]]:
            continue
        hits = D._nonzero_after(work[r], pos - 1)
        print('   pos', pos, 'row', r, 'hits', hits)
        if len(hits) and hits[0] == pos:
            if chosen < 0:
                chosen = r
            else:
                chosen = -2
                break
    print('pos', pos, 'chosen', chosen)
    if chosen < 0:
        break
    claimed[pos] = True
    rank[pos] = chosen