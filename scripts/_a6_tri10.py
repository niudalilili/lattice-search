def walk2(dense, lead):
    n = len(dense)
    claimed = [False] * n
    for pos in range(len(dense[0])):
        holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
        if not holders:
            return 'empty'
        if len(holders) > 1:
            return 'multi'
        row = holders[0]
        if not (lead[row] == pos):
            return 'notlead'
        claimed[row] = True
    return 'ok'
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0]]
lead = {0: 0, 1: 1, 2: 2}
print('3 rows ->', walk2(dense, lead))
n = 3
claimed = [False] * n
pos = 0
holders = [r for r in range(n) if not claimed[r] and dense[r][pos]]
print('holders', holders, 'len', len(holders))
print('cmp >1', len(holders) > 1)
row = holders[0]
print('row', row, 'lead', lead[row], 'eq', lead[row] == pos)