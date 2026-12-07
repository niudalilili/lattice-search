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
print('result', gateV([[2, 0, 0, 0], [6, 8, 0, 0], [-6, -6, 5, 0], [4, 3, 1, 3]], 4))
co = gateV.__code__
print('argcount', co.co_argcount, 'nlocals', co.co_nlocals, 'names', co.co_names, 'consts', co.co_consts[:8])
for c in co.co_consts:
    if hasattr(c, 'co_code'):
        print('  const code:', c.co_name, c.co_names, c.co_consts)
dis.dis(gateV.__code__.co_consts[6])