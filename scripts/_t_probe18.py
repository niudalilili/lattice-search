def gateX(dense, width):
    n = len(dense)
    claimed = [False] * n
    for c in range(width):
        cand = [r for r in range(n) if not claimed[r] and dense[r][c]]
        print('   col', c, 'cand', cand)
        if not cand:
            continue
        claimed[cand[0]] = True
D3 = [[1, 2, 0], [0, 1, 0], [0, 0, 1]]
print('--- 3x3, expect cand shrinking ---')
gateX(D3, 3)
print('--- 3x3 again ---')
gateX(D3, 3)
print('--- 2x2 ---')
gateX([[1, 0], [0, 1]], 2)