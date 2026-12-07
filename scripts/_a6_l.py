import itertools
from lattice_search import det_analysis as D
def walk(dense, lead, width):
    n = len(dense)
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    for pos in range(width):
        live = D._live_candidates(work, claimed, pos, n)
        if len(live) > 1:
            return 'multi', pos
        claimed[live[0]] = True
    return 'ok', width
rows1 = [[8,0,0],[6,9,0],[1,2,8]]
rows2 = [[8,0,0,0],[0,9,0,0],[0,0,8,0],[0,0,0,4]]
rows3 = [[8,0,0],[0,9,0],[0,0,8]]
for dense, w in ((rows1, 3), (rows2, 4), (rows3, 3)):
    print(len(dense), walk(dense, [0]*len(dense), w))
print('--- reverse order ---')
for dense, w in ((rows3, 3), (rows2, 4), (rows1, 3)):
    print(len(dense), walk(dense, [0]*len(dense), w))