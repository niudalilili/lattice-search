def walk(dense, lead):
    n = len(dense)
    claimed = [False] * n
    for pos in range(len(dense[0])):
        holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
        print('   pos', pos, 'holders', holders)
        if not holders:
            return 'empty'
        if len(holders) > 1:
            return 'multi'
        row = holders[0]
        if not (lead[row] == pos):
            return 'notlead'
        claimed[row] = True
    return 'ok'
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
lead = {0: 0, 1: 1, 2: 2, 3: 3, 4: 4}
print('result', walk(dense, lead))