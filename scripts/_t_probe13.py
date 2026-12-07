def gateN(dense):
    n = len(dense)
    claimed = [False] * n
    for c in range(n):
        piv = -1
        for r in range(n):
            if claimed[r]:
                continue
            if dense[r][c]:
                piv = r
                break
        claimed[piv] = True
    return claimed
print(gateN([[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]))