def gate(dense):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(len(dense[0])):
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                print('   set piv per bool', r)
                break
        if piv < 0:
            continue
        claimed[piv] = True
        ticks += 1
    return ticks
print('ticks', gate([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]))

x = [False, False, False, False]
y = [True, False, False, False]
print('bool and', x[0] and 5, '| not', not x[0], '| combo', (not x[0]) and (not x[0]) and 7)
print('cond', (not x[0]) and 7, (not y[0]) and 7)