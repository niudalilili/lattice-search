def gateN(dense):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for r in range(n):
        for c in range(n):
            if claimed[r]:
                continue
            if dense[r][c]:
                claimed[r] = True
                ticks += 1
    return ticks
print(gateN([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]))