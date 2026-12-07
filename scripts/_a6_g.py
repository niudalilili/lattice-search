from lattice_search import det_analysis as D
def walk(dense, lead, width, n, tag):
    work = []
    for row in dense:
        work.append(list(row))
    claimed = [False] * n
    status = 'ok'
    for pos in range(width):
        live = D._live_candidates(work, claimed, pos, n)
        if len(live) > 1:
            status = 'multi'
            break
        if len(live) == 0:
            status = 'empty'
            break
        claimed[live[0]] = True
    print(tag, 'status', status, 'claimed', claimed)
walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3, 'one')
walk([[8,0,0],[6,9,0],[1,2,8]], [0,1,2], 3, 3, 'two')
walk([[8,0,0,0],[0,9,0,0],[0,0,8,0],[0,0,0,4]], [0,1,2,3], 4, 4, 'diag')
walk([[1,2],[0,1]], [0,1], 2, 2, 'small')