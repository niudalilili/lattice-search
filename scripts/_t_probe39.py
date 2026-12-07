def gateT(dense):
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
        if hits:
            return False
        claimed[piv] = True
        ticks += 1
    return ticks == n
tr = [[2,0,0,0],[6,8,0,0],[-6,-6,5,0],[4,3,1,3]]
print('IS TRI', gateT(tr), 'expect True')

def dbg(dense):
    n = len(dense)
    claimed = [False] * n
    for c in range(n):
        cand = [r for r in range(n) if not claimed[r] and dense[r][c]]
        print('   col', c, 'cand', cand)
        if not cand:
            continue
        claimed[cand[0]] = True
        print('   claimed now', claimed)
dbg(tr)