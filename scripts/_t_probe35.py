def strip(dense):
    n = len(dense)
    out = []
    for r in range(n):
        row = []
        for c in range(n):
            if c > r:
                row.append(0)
            else:
                row.append(dense[r][c])
        out.append(row)
    return out
def gate(dense):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(n):
        piv = -1
        for r in range(n):
            if not claimed[r] and dense[r][c]:
                piv = r
                break
        if piv < 0:
            continue
        hits = [r for r in range(n) if not claimed[r] and r != piv and dense[r][c]]
        print(' col', c, 'piv', piv, 'hits', hits)
        if hits:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
tr = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
print('stripped', strip(tr))
print('gate(tr)', gate(tr))