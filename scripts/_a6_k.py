from lattice_search import det_analysis as D
def trace_live(work, claimed, pos, n):
    return D._live_candidates(work, claimed, pos, n)
def walk(dense, lead, width, n):
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    status = 'ok'
    free = n
    for pos in range(width):
        live = trace_live(work, claimed, pos, n)
        print('  pos', pos, 'live', live, 'claimed', claimed)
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
print('A', walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3))
print('B', walk([[2,0,0],[0,3,0],[0,0,4]], [0,1,2], 3, 3))