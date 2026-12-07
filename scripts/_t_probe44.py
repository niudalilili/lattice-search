def gateF(tri):
    n = tri['n']
    claimed = tri['claimed']
    ticks = 0
    log = tri['log']
    for c in range(n):
        piv = -1
        for r in range(n):
            if claimed[r]:
                continue
            if tri['m'][r][c]:
                piv = r
                break
        if piv < 0:
            continue
        blocked = False
        for r in range(n):
            if claimed[r]:
                continue
            if r == piv:
                continue
            if tri['m'][r][c]:
                blocked = True
                break
        log.append((c, piv, blocked))
        if blocked:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
M = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
tri = {'n': 4, 'claimed': [False, 0, 0, 0], 'm': M, 'log': []}
print('IS TRI', gateF(tri), 'expect True')
print('log', tri['log'])