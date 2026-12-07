def gateS(tri):
    n = tri['n']
    claimed = tri['claimed']
    ticks = 0
    for c in range(n):
        piv = -1
        for r in range(n):
            if not claimed[r] and tri['m'][r][c]:
                piv = r
                break
        if piv < 0:
            continue
        hits = [r for r in range(n) if not claimed[r] and r != piv and tri['m'][r][c]]
        tri['log'].append((c, piv, hits))
        if hits:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
M = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
tri = {'n': 4, 'claimed': [False] * 4, 'm': M, 'log': []}
print('IS TRI', gateS(tri), 'expect True')
print('log', tri['log'])