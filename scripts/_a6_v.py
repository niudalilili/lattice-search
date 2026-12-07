from lattice_search import det_analysis as D
work = [[8, 0, 0], [6, 9, 0], [1, 2, 8]]
claimed = [False, False, False]
lead = [0, 1, 2]
rank = [-1, -1, -1]
pos = 0
n = 3
chosen = -1
for r in range(n):
    if lead[r] < 0:
        continue
    if claimed[lead[r]]:
        continue
    hits = D._nonzero_after(work[r], pos - 1)
    print('row', r, 'hits', hits)
    if not len(hits):
        continue
    if hits[0] != pos:
        print('   skip: hits[0]', hits[0], '!= pos', pos)
        continue
    if not (chosen < 0):
        chosen = -2
        break
    chosen = r
print('chosen', chosen)