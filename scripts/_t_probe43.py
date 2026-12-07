def gateF(tri):
    n = tri['n']
    claimed = tri['claimed']
    ticks = 0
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
        if blocked:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
M = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
tri = {'n': 4, 'claimed': [False, 0, 0, 0], 'm': M}
print('IS TRI', gateF(tri), 'expect True')
tri2 = {'n': 4, 'claimed': [False, 0, 0, 0], 'm': [[1,2,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]}
print('OFF', gateF(tri2), 'expect False')