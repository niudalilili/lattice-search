x = True
y = False
print('a', not y and x)
z = [0, 1, 2, 3]
print('b', [r for r in range(4)])
dense = [[8, 0, 0, 0, 0], [6, 9, 0, 0, 0], [1, 2, 8, 0, 0], [-4, 6, 2, 4, 0], [4, 3, 6, -4, 8]]
claimed = [False, False, False, False, False]
for pos in range(5):
    holders = [r for r in range(5) if not claimed[r] and dense[r][pos]]
    print('pos', pos, 'holders', holders)
    if not holders:
        print('  empty'); continue
    if len(holders) > 1:
        print('  multi'); continue
    claimed[holders[0]] = True