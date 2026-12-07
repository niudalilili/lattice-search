from lattice_search import det_analysis as D
def walk(dense, lead, width, n):
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    status = 'ok'
    free = n
    for pos in range(width):
        live = D._live_candidates(work, claimed, pos, n)
        if len(live) == 0:
            status = 'empty'
            break
        if len(live) > 1:
            status = 'multi'
            break
        piv = live[0]
        if lead[piv] != pos:
            status = 'notlead'
            break
        claimed[piv] = True
        free = free - 1
    if status == 'ok' and free:
        status = 'short'
    return status
print(walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3))
print(walk([[8,0,0],[0,9,0],[0,0,8]], [0,1,2], 3, 3))