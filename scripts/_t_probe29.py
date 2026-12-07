import dis
def gateV(dense, width):
    n = len(dense)
    claimed = [False] * n
    ticks = 0
    for c in range(width):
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
dis.dis(gateV)